"""Local translated search, with a reusable index and a checked query crosswalk."""
import argparse
from contextlib import contextmanager
import gzip
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from envrna import digest, read_text, sequences

FIELDS = 'qseqid sseqid bitscore evalue pident length qstart qend qlen sstart send slen qframe'.split()
# Alignments are reduced only after retrieving competitors within the score window.
SETTINGS = ['--evalue','1e-5','--top','10','--max-hsps','1','--un','unaligned.fa',
            '--block-size','0.5','--index-chunks','4','--sensitive']
INDEX_OUTPUTS = ('proteins.dmnd','reference.tsv.gz')
SEARCH_OUTPUTS = ('queries.tsv.gz','matches.tsv.gz','unmatched.txt.gz')


def require(ok, message):
    if not ok:
        raise ValueError(message)


@contextmanager
def staging(out):
    out = Path(out)
    require(not out.exists() and not out.is_symlink(), f'Output exists: {out}')
    out.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(dir=out.parent, prefix='.envrna-'))
    try:
        yield stage
        require(not out.exists() and not out.is_symlink(), 'Output appeared while working')
        stage.rename(out)
    finally:
        if stage.exists():
            shutil.rmtree(stage)


def record(stage, manifest, files):
    manifest['output_sha256'] = {name:digest(stage/name) for name in files}
    manifest['engine_sha256'] = digest(Path(__file__))
    (stage/'receipt.json').write_text(json.dumps(manifest, indent=2, sort_keys=True)+'\n')


def check(directory, kind, files):
    meta = json.loads((directory/'receipt.json').read_text())
    require(meta['kind'] == kind, 'Wrong artifact type')
    for name in files:
        require(meta['output_sha256'][name] == digest(directory/name), 'Checksum mismatch: '+name)
    return meta


def binary(program):
    exe = shutil.which(str(program))
    require(exe is not None, 'DIAMOND not found. Use --diamond with an executable path.')
    version = subprocess.check_output([exe,'version'],text=True).strip()
    return str(Path(exe).resolve()), version


def execute(cmd, cwd):
    with (cwd/'diamond.log').open('w') as log:
        result = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=cwd)
    if result.returncode:
        raise RuntimeError('DIAMOND failed: '+(cwd/'diamond.log').read_text()[-1100:])


def proteins(source):
    """UniProtKB canonical FASTA. Keep the primary accession and source taxon."""
    with read_text(source) as f:
        header, parts = None, []
        for line in f:
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(parts)
                header, parts = line[1:].strip(), []
            elif line.strip():
                require(header is not None, 'Expected FASTA header')
                parts.append(line.strip().upper())
        require(header is not None, 'No proteins')
        yield header, ''.join(parts)


def parse_header(header):
    if header.startswith('gb|'):
        m = re.fullmatch(r'gb\|([A-Z]{3}[0-9]{5,}\.\d+)\|(\d+) ([^\t]+) OS=([^\t]+)',header)
        require(m and int(m[2])>0,'Invalid GenBank header: '+header[:100])
        return m[1],int(m[2]),m[3],m[4],'','gb'
    if header.startswith('ref|'):
        m = re.fullmatch(r'ref\|([A-Z]{2}_\d+\.\d+)\|(\d+) ([^\t]+) OS=([^\t]+)',header)
        require(m and int(m[2])>0,'Invalid RefSeq header: '+header[:100])
        return m[1],int(m[2]),m[3],m[4],'','ref'
    m = re.fullmatch(r'(sp|tr)\|([^|\s]+)\|\S+ (.+?) OS=(.+?) OX=(\d+)(?: (.*))?', header)
    require(m, 'Expected UniProt OS and OX tags: '+header[:100])
    kind, accession, description, organism, taxon, rest = m.groups()
    gene = re.search(r'(?:^| )GN=([^ ]+)', rest or '')
    return accession, int(taxon), description, organism, gene[1] if gene else '', kind


def build(source, out, program, threads):
    exe, version = binary(program)
    require(threads > 0, 'Threads must be positive')
    sha = digest(source)
    with staging(out) as stage:
        seen = set()
        with (stage/'reference.faa').open('w') as seq, gzip.open(
                stage/'reference.tsv.gz','wt',compresslevel=3) as info:
            for i,(header, protein) in enumerate(proteins(source),1):
                fields = parse_header(header)
                require(fields[0] not in seen, 'Repeated accession: '+fields[0])
                seen.add(fields[0])
                require(re.fullmatch('[A-Z]+',protein), f'Invalid protein {fields[0]}')
                require(not any('\t' in str(x) for x in fields), 'Tab in protein metadata')
                seq.write(f'>P{i}\n{protein}\n')
                info.write('\t'.join(map(str,(f'P{i}',*fields)))+'\n')
        cmd = [exe,'makedb','--in','reference.faa','--db','proteins','--threads',str(threads)]
        execute(cmd,stage)
        require(sha==digest(source),'Protein reference changed during index build')
        (stage/'reference.faa').unlink()
        record(stage,dict(kind='index-v1',source_sha256=sha,n_proteins=len(seen),
                          version=version,command=['diamond']+cmd[1:]), INDEX_OUTPUTS)


def search(fasta, db, out, program, threads):
    require(threads > 0,'Threads must be positive')
    exe, version = binary(program)
    meta = check(db,'index-v1',INDEX_OUTPUTS)
    fasta_sha = digest(fasta)
    with staging(out) as stage:
        seen = set()
        with (stage/'query.fa').open('w') as fa, gzip.open(stage/'queries.tsv.gz','wt',
                compresslevel=3) as names:
            for i,(key,seq) in enumerate(sequences(fasta),1):
                require(key not in seen, 'Repeated transcript '+key)
                seen.add(key)
                fa.write(f'>Q{i}\n{seq.replace("U","T")}\n')
                names.write(f'Q{i}\t{key}\t{len(seq)}\n')
        n = len(seen)
        del seen
        cmd = [exe,'blastx','--db',str((db/'proteins.dmnd').resolve()),'--query','query.fa',
               '--threads',str(threads),'--out','matches.tsv','--tmpdir','.',
               *SETTINGS,'--outfmt','6',*FIELDS]
        execute(cmd,stage)
        require(fasta_sha == digest(fasta),'FASTA changed during search')
        require(meta['output_sha256']['proteins.dmnd']==digest(db/'proteins.dmnd'),
                'Index changed during search')
        state = bytearray(n+1)
        last = 0
        with (stage/'matches.tsv').open('rb') as raw, gzip.open(stage/'matches.tsv.gz','wb',
                compresslevel=2) as zipped:
            for line in raw:
                ident = line.split(b'\t',1)[0]
                q = int(ident[1:])
                require(ident == f'Q{q}'.encode() and 0 < q <= n and q >= last,
                        'Unknown or out-of-order DIAMOND query')
                state[q] = 1
                last = q
                zipped.write(line)
        missed = stage/'unaligned.fa'
        with gzip.open(stage/'unmatched.txt.gz','wt',compresslevel=2) as un:
            if missed.stat().st_size:
                for ident,_ in sequences(missed):
                    q = int(ident[1:])
                    require(ident == f'Q{q}' and 0 < q <= n and not state[q],
                            'Invalid or duplicate unaligned query')
                    state[q] = 2
                    un.write(ident+'\n')
        require(state.count(0)==1, f'Unaccounted DIAMOND queries: {state.count(0)-1}')
        for name in ['query.fa','matches.tsv','unaligned.fa']:
            (stage/name).unlink()
        cmd[3] = 'INDEX/proteins.dmnd'
        record(stage,dict(kind='search-v1',version=version,command=['diamond']+cmd[1:],
                          fasta_sha256=fasta_sha,transcripts=n,matched=state.count(1),
                          unmatched=state.count(2),db_sha256=meta['output_sha256'],
                          reference_sha256=meta['source_sha256'],fields=FIELDS), SEARCH_OUTPUTS)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='operation', required=True)
    for name in ('index','search'):
        command = sub.add_parser(name)
        command.add_argument('--out',type=Path, required=True)
        command.add_argument('--diamond',default='diamond')
        command.add_argument('--threads',type=int,default=4)
        if name=='index':
            command.add_argument('--proteins',type=Path,required=True)
        else:
            command.add_argument('--fasta',type=Path,required=True)
            command.add_argument('--db',type=Path,required=True)
    a = p.parse_args()
    if a.operation=='index':
        build(a.proteins,a.out,a.diamond,a.threads)
    else:
        search(a.fasta,a.db,a.out,a.diamond,a.threads)
