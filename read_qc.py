"""Check paired, four-line Phred+33 FASTQ, trim with fastp and publish complete pairs."""
import gzip
import json
import re
import sqlite3
import subprocess
import tempfile
from contextlib import closing, contextmanager
from itertools import zip_longest
from pathlib import Path

DNA = re.compile(rb"[ACGTNacgtn]+")
QUALITY = re.compile(rb"[!-~]+")
Q30_LOW = re.compile(rb"[!-\x3e]")
SRA_MATE = re.compile(rb"([SED]RR[0-9]+\.[0-9]+)\.([12])")


def name(header, side):
    """Check mate markers on FASTQ IDs, CASAVA descriptions and ENA spot names."""
    if not header.startswith(b'@') or not header[1:2].strip() or not header.isascii():
        raise ValueError("Invalid FASTQ identifier")
    fields = header[1:].split()
    token = fields[0]
    markers = []
    if token.endswith((b'/1', b'/2')):
        markers.append(token[-1:])
        token = token[:-2]
    else:
        match = SRA_MATE.fullmatch(token)
        if match:
            token, marker = match.groups()
            markers.append(marker)
    if len(fields) > 1:
        second = fields[1]
        if second.endswith((b'/1', b'/2')):
            markers.append(second[-1:])
        if second in (b'1', b'2') or second.startswith((b'1:', b'2:')):
            markers.append(second[:1])
    if not QUALITY.fullmatch(token) or any(m != side for m in markers):
        raise ValueError("Invalid identifier or incorrect FASTQ mate marker")
    return token, bool(markers)


def records(path, side):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rb') as src:
        for number, header in enumerate(src, 1):
            header = header.rstrip(b'\r\n')
            key = name(header, side)
            seq = src.readline().rstrip(b'\r\n')
            plus = src.readline().rstrip(b'\r\n')
            qual = src.readline().rstrip(b'\r\n')
            if (not plus.startswith(b'+') or not DNA.fullmatch(seq)
                    or len(qual) != len(seq) or not QUALITY.fullmatch(qual)):
                raise ValueError(f"Invalid or truncated FASTQ record {number} in {path.name}")
            yield key, header[1:], seq, qual


def pairs(left, right):
    for i, (a, b) in enumerate(zip_longest(records(left, b'1'), records(right, b'2')), 1):
        if not a or not b or a[0] != b[0]:
            raise ValueError(f"Unequal, unmatched or out-of-order FASTQ mates at pair {i}")
        yield a[0][0], (a, b)


class Metrics:
    def __init__(self):
        self.count = self.bases = self.gc = self.ns = self.q30 = 0

    def add(self, record):
        seq, qual = record[2].upper(), record[3]
        self.count += 1
        self.bases += len(seq)
        self.gc += seq.count(b'G') + seq.count(b'C')
        self.ns += seq.count(b'N')
        self.q30 += len(qual) - len(Q30_LOW.findall(qual))

    def report(self):
        return dict(reads=self.count, bases=self.bases, mean_length=self.bases / self.count,
                    gc_fraction=self.gc / self.bases, n_fraction=self.ns / self.bases,
                    q30_fraction=self.q30 / self.bases)


def preflight(inputs, directory):
    # A disk-backed exact name set keeps memory bounded even for deep libraries.
    stats = [Metrics(), Metrics()]
    with closing(sqlite3.connect(directory / 'unique.db')) as db:
        db.execute('PRAGMA cache_size=-16384')
        db.execute('CREATE TABLE names (id BLOB PRIMARY KEY) WITHOUT ROWID')
        for key, pair in pairs(*inputs):
            try:
                db.execute('INSERT INTO names VALUES (?)', (key,))
            except sqlite3.IntegrityError as exc:
                raise ValueError('Duplicate source fragment identifier') from exc
            for m, read in zip(stats, pair):
                m.add(read)
    if not stats[0].count:
        raise ValueError("Empty FASTQ library")
    return stats


@contextmanager
def compressed(path):
    with path.open('xb') as f, gzip.GzipFile(filename='', mode='wb', fileobj=f,
                                             compresslevel=2, mtime=0) as z:
        yield z


def verify_pairs(sample, inputs, trimmed, clips, minimum, tmp):
    """The two retained files must form one ordered subsequence of the input pairs."""
    stats = [Metrics(), Metrics()]
    with compressed(tmp/'R1.fq.gz') as f1, compressed(tmp/'R2.fq.gz') as f2, \
            compressed(tmp/'ids.tsv.gz') as names:
        names.write(b'fragment\tinput_pair\toriginal_r1\toriginal_r2\n')
        remaining = pairs(*trimmed)
        current = next(remaining, None)
        for i, (key, originals) in enumerate(pairs(*inputs), 1):
            if current is None or current[0] != key:
                continue
            ident = f'{sample}.{i}'.encode('ascii')
            for mate, (src, found, clip, dst, m) in enumerate(
                    zip(originals, current[1], clips, (f1, f2), stats), 1):
                seq, qual = found[2:]
                end = clip + len(seq)
                if (len(seq) < minimum or src[2][clip:end].upper() != seq.upper()
                        or src[3][clip:end] != qual):
                    raise ValueError(f"Unexpected transformed read at pair {i}, mate {mate}")
                dst.write(b'@' + ident + b'/' + str(mate).encode() + b'\n'
                          + seq.upper() + b'\n+\n' + qual + b'\n')
                m.add(found)
            names.write(b'\t'.join([ident, str(i).encode(),
                        *[r[1].split()[0] for r in originals]]) + b'\n')
            current = next(remaining, None)
        if current is not None:
            raise ValueError('Unknown, repeated or reordered fragment in trimmed output')
    if not stats[0].count:
        raise ValueError('No complete read pairs survived trimming')
    return stats


def process(sample, r1, r2, out, threads, min_length=40, clip_r1=0, clip_r2=0):
    """Process one library in an empty output directory. Both clips are explicit."""
    if not isinstance(sample, str) or not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]*', sample):
        raise ValueError('Unsafe sample identifier')
    if (not all(type(v) is int and v >= 0 for v in (threads, min_length, clip_r1, clip_r2))
            or not threads or not min_length):
        raise ValueError('Invalid trimming options')
    inputs = [Path(p).resolve(strict=True) for p in (r1, r2)]
    out = Path(out).resolve(strict=True)
    if not all(p.is_file() for p in inputs) or inputs[0].samefile(inputs[1]):
        raise ValueError('Provide distinct regular files for each mate')
    if not out.is_dir() or any(out.iterdir()):
        raise ValueError('Provide an empty directory for QC')
    def identities():
        return [(s.st_ino, s.st_size, s.st_mtime_ns) for s in map(Path.stat, inputs)]
    before = identities()
    with tempfile.TemporaryDirectory(dir=out) as directory:
        raw = preflight(inputs, Path(directory))
    with tempfile.TemporaryDirectory(dir=out) as directory:
        tmp = Path(directory)
        trimmed = [tmp/'left.fq', tmp/'right.fq']
        report, html = out/'fastp.json', out/'fastp.html'
        cmd = ['fastp', '--in1', str(inputs[0]), '--in2', str(inputs[1]),
               '--out1', str(trimmed[0]), '--out2', str(trimmed[1]),
               '--thread', str(min(threads, 16)), '--length_required', str(min_length),
               '--detect_adapter_for_pe', '--trim_front1', str(clip_r1),
               '--trim_front2', str(clip_r2), '--json', str(report), '--html', str(html)]
        with (out/'fastp.log').open('xb') as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        data = json.loads(report.read_text())
        if not html.stat().st_size:
            raise ValueError('Missing fastp HTML report')
        clean = verify_pairs(sample, inputs, trimmed, (clip_r1, clip_r2), min_length, tmp)
        for stage, metrics in [('before_filtering', raw), ('after_filtering', clean)]:
            record = data['summary'][stage]
            if (record['total_reads'] != 2 * metrics[0].count
                    or record['total_bases'] != sum(m.bases for m in metrics)):
                raise ValueError(f'fastp count mismatch at {stage}')
        if identities() != before:
            raise ValueError('Source changed during trimming')
        result = dict(sample=sample, raw_pairs=raw[0].count, kept_pairs=clean[0].count,
                      removed_pairs=raw[0].count - clean[0].count, kept_bases=sum(m.bases for m in clean),
                      raw_bases=sum(m.bases for m in raw), min_length=min_length,
                      clip_r1=clip_r1, clip_r2=clip_r2, fastp_version=data['summary'].get('fastp_version'),
                      filtering_result=data['filtering_result'], paired_only=True,
                      raw=[m.report() for m in raw], kept=[m.report() for m in clean])
        for file in ('R1.fq.gz', 'R2.fq.gz', 'ids.tsv.gz'):
            (tmp/file).rename(out/file)
        with (out/'qc.json').open('x') as f:
            json.dump(result, f, indent=2, sort_keys=True)
            f.write('\n')
    return result
