"""Build and verify paired CladeWeave panels from versioned NCBI coding sequences."""
import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import zlib

from cladeweave_version import __version__
from envrna import DNA
from search import digest, parse_header, proteins, require, staging
from taxonomy import DEFAULT_GROUPS, Taxonomy


DEFAULT = Path(__file__).resolve().parent / 'references' / 'compact.json'
COMPACT_SHA256 = '0325a320fb9ec2052b98fd6fd4e4d6fd953a4761304656bb62db63e6be721099'
COMPACT_FASTA = {
    'base.faa': 'a93ddb871ed4538fcf5e88b34284438637de1b5d9eb0a9de911842bae48ec263',
    'base.fna': 'd01afd35d19cf3cbf1555d4f3e62180e4206919cef885cc90e69a3e1a16b8c7f',
    'broad.faa': '58cf4c0a351ab9e60ac39d861b1a879617632e2328bee67ceecf004dfc46ea94',
    'broad.fna': 'edb3ae6df4868d1854ad95efd3b734089a9d2b5628a4427674bea1d001d29e48',
}
TAXONOMY = ('nodes.dmp', 'merged.dmp')
OUTPUTS = (*COMPACT_FASTA, *TAXONOMY, 'manifest.json')
CDS = 'cds_from_genomic.fna.gz'
MAX_BASES = 3_900_000_000  # nucleotide.search uses a single minimap2 index
CODE = dict(zip(map(''.join, product('TCAG', repeat=3)),
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))


def read_json(path):
    def unique(pairs):
        result = dict(pairs)
        require(len(result) == len(pairs), f'Duplicate JSON key in {path}')
        return result

    require(path.is_file() and path.stat().st_size <= 2**20, f'Missing or oversized file: {path}')
    data = json.loads(path.read_text(encoding='utf-8'), object_pairs_hook=unique)
    require(isinstance(data, dict), f'Expected JSON object in {path}')
    return data


def source_url(row):
    """Derive the HTTPS URL. A manifest cannot specify a host or arbitrary path."""
    parts = re.fullmatch(r'(GC[AF])_(\d{3})(\d{3})(\d{3})\.[1-9]\d*', row['assembly'], re.ASCII)
    directory = row['directory']
    require(parts and re.fullmatch(re.escape(row['assembly']) + r'_[A-Za-z0-9_.+-]+', directory),
            'Invalid NCBI assembly or directory')
    return ('https://ftp.ncbi.nlm.nih.gov/genomes/all/' + '/'.join(parts.groups()) +
            f'/{directory}/{directory}_{CDS}')


def load_manifest(path):
    data = read_json(path)
    require(set(data) == {'schema', 'taxonomy', 'sources'} and data['schema'] == 'cladeweave-cds-v1',
            'Expected cladeweave-cds-v1 manifest')
    tax = data['taxonomy']
    require(isinstance(tax, dict) and set(tax) == set(TAXONOMY), 'Pin nodes.dmp and merged.dmp')
    rows = data['sources']
    require(isinstance(rows, list) and rows, 'Missing reference sources')
    fields = {'assembly', 'directory', 'panel', 'taxid', 'organism', 'lineage', 'bytes', 'sha256'}
    seen = set()
    for row in rows:
        require(isinstance(row, dict) and set(row) == fields, 'Invalid source fields')
        for key in fields - {'taxid', 'bytes'}:
            value = row[key]
            require(isinstance(value, str) and value.strip() and value.isprintable() and
                    len(value) <= 255 and ' OS=' not in value, 'Invalid source field ' + key)
        require(row['panel'] in ('base', 'broad'), 'Use panel base or broad')
        require(type(row['taxid']) is int and row['taxid'] > 1, 'Invalid taxid')
        require(type(row['bytes']) is int and 0 < row['bytes'] <= 2**30, 'Invalid compressed size')
        source_url(row)
        require(row['assembly'] not in seen, 'Duplicate assembly ' + row['assembly'])
        seen.add(row['assembly'])
    for sha in [*tax.values(), *(row['sha256'] for row in rows)]:
        require(isinstance(sha, str) and re.fullmatch('[0-9a-f]{64}', sha), 'Invalid SHA-256 digest')
    require(len({r['sha256'] for r in rows}) == len(rows), 'Repeated source file')
    require(sum(r['bytes'] for r in rows) <= 4 * 2**30, 'More than 4 GiB of compressed sources')
    require(len({r['lineage'] for r in rows if r['panel'] == 'base'}) >= 2,
            'The base panel needs at least two competing lineages')
    require(any(r['panel'] == 'broad' for r in rows), 'Supply at least one broad addition')
    return data


def fetch(row, dest, inputs):
    if inputs is not None:
        source = inputs / row['assembly'] / CDS
        require(source.is_file() and source.stat().st_size == row['bytes'], f'Missing or wrong size: {source}')
        shutil.copyfile(source, dest)
    else:
        subprocess.run(['curl', '-q', '--proto', '=https', '-fsS', '--connect-timeout', '15',
                        '--max-time', '240', '--retry', '2', '--max-filesize', str(row['bytes']),
                        '--output', str(dest), source_url(row)], check=True)
    require(dest.stat().st_size == row['bytes'] and digest(dest) == row['sha256'],
            f"CDS size or checksum mismatch for {row['assembly']}. Check the pinned source release.")


def records(path):
    """Read NCBI gzip FASTA incrementally. Bound both decompression and record memory."""
    header = None
    expanded = size = 0
    with gzip.open(path, 'rb') as f:
        while True:
            raw = f.readline(65537)
            if not raw:
                break
            expanded += len(raw)
            require(len(raw) <= 65536 and expanded <= 4 * 2**30, 'Oversized CDS file or line')
            line = raw.decode('utf-8').rstrip('\r\n')
            if line.startswith('>'):
                if header is not None:
                    require(size, 'Empty CDS')
                    yield header, ''.join(parts)
                header, parts, size = line[1:], [], 0
                require(header.isprintable() and '[gbkey=CDS]' in header, 'Expected NCBI CDS headers')
            elif line:
                line = line.upper()
                require(header is not None and re.fullmatch('[ACGTRYSWKMBDHVN]+', line),
                        'Invalid DNA or missing CDS header')
                size += len(line)
                require(size <= 2**20, 'Oversized CDS record')
                parts.append(line)
    require(header is not None and size, 'Missing or empty CDS')
    yield header, ''.join(parts)


def paired(path, row, stats):
    """Follow the complete-CDS screen used in community/origin/inputs_public.py."""
    kind = 'ref' if row['assembly'].startswith('GCF_') else 'gb'
    for header, dna in records(path):
        stats['read'] += 1
        ids = re.findall(r'\[protein_id=([^\]]+)\]', header)
        require(len(ids) <= 1, 'Ambiguous protein identifier')
        if not ids or any(flag in header for flag in ('<', '>', '[partial', '[pseudo', '[exception',
                                                     '[transl_except', '[frame', '[transl_table')):
            stats['annotation_excluded'] += 1
            continue
        if not (300 <= len(dna) <= 7500 and len(dna) % 3 == 0 and re.fullmatch('ATG[ACGT]+', dna)):
            stats['sequence_excluded'] += 1
            continue
        aa = ''.join(CODE[dna[i:i+3]] for i in range(0, len(dna), 3))
        if aa[-1] != '*' or '*' in aa[:-1]:
            stats['stop_excluded'] += 1
            continue
        accession = ids[0]
        name = re.search(r'\[protein=(.+?)\](?= \[\w+=|$)', header)
        title = name[1] if name else 'translated CDS'
        protein = f"{kind}|{accession}|{row['taxid']} {title} OS={row['organism']}"
        require(parse_header(protein)[:4] == (accession, row['taxid'], title, row['organism']),
                'Inconsistent protein header')
        stats['pairs'] += 1
        stats['bases'] += len(dna)
        yield accession, f'>{protein}\n{aa[:-1]}\n', f">cds_{accession} taxid={row['taxid']}\n{dna}\n"


def make_panels(stage, rows, inputs):
    counts = {}
    seen = set()
    bases = 0
    with ExitStack() as files:
        handles = {name: files.enter_context((stage / name).open('x', encoding='utf-8', newline='\n'))
                   for name in COMPACT_FASTA}
        for row in sorted(rows, key=lambda r: r['panel']):
            assembly = row['assembly']
            print(f"{assembly}  {row['organism']}", file=sys.stderr, flush=True)
            path = stage / CDS
            fetch(row, path, inputs)
            stats = counts[assembly] = Counter()
            for accession, aa, nt in paired(path, row, stats):
                require(accession not in seen, 'Repeated protein accession ' + accession)
                seen.add(accession)
                require(bases + stats['bases'] <= MAX_BASES, 'Reference exceeds the single-index limit')
                for panel in (('base', 'broad') if row['panel'] == 'base' else ('broad',)):
                    handles[panel + '.faa'].write(aa)
                    handles[panel + '.fna'].write(nt)
            require(stats['pairs'] > 0, 'No eligible CDS for ' + assembly)
            bases += stats['bases']
            path.unlink()
    return counts


def check_compact(hashes):
    if hashes['manifest.json'] == COMPACT_SHA256:
        require(all(hashes[k] == v for k, v in COMPACT_FASTA.items()),
                'Compact panel differs from the pinned release')


def build(out, inputs=None, manifest=None, taxonomy=None):
    manifest = Path(manifest) if manifest else DEFAULT
    taxonomy = Path(taxonomy) if taxonomy else manifest.parent
    inputs = Path(inputs) if inputs else None
    with staging(out) as stage:
        require(manifest.is_file() and manifest.stat().st_size <= 2**20, 'Missing or oversized manifest')
        shutil.copyfile(manifest, stage / 'manifest.json')
        if manifest.resolve() == DEFAULT:
            require(digest(stage / 'manifest.json') == COMPACT_SHA256, 'Changed bundled manifest')
        data = load_manifest(stage / 'manifest.json')
        for name in TAXONOMY:
            source = taxonomy / name
            require(source.is_file() and source.stat().st_size <= 2**30, f'Missing or oversized {name}')
            shutil.copyfile(source, stage / name)
            require(digest(stage / name) == data['taxonomy'][name], f'Checksum mismatch for {name}')
        tree = Taxonomy(stage / 'nodes.dmp', stage / 'merged.dmp')
        for row in data['sources']:
            require(tree.label(row['taxid']) == row['lineage'],
                    f"Missing or incompatible taxid for {row['assembly']}")
        counts = make_panels(stage, data['sources'], inputs)
        receipt = dict(schema='cladeweave-refs-v1', version=__version__, builder_sha256=digest(Path(__file__)),
                       groups_sha256=digest(DEFAULT_GROUPS), sources=counts,
                       output_sha256={name: digest(stage / name) for name in OUTPUTS})
        check_compact(receipt['output_sha256'])
        (stage / 'receipt.json').write_text(json.dumps(receipt, sort_keys=True, indent=2) + '\n')
    return receipt


def verify(refs, manifest=None):
    refs = Path(refs)
    receipt = read_json(refs / 'receipt.json')
    require(receipt.get('schema') == 'cladeweave-refs-v1' and
            receipt.get('groups_sha256') == digest(DEFAULT_GROUPS), 'Incompatible reference receipt')
    expected = receipt.get('output_sha256')
    require(isinstance(expected, dict) and set(expected) == set(OUTPUTS), 'Incomplete reference receipt')
    for name in OUTPUTS:
        path = refs / name
        require(path.is_file() and not path.is_symlink() and digest(path) == expected[name],
                'Changed reference file ' + name)
    if manifest is not None:
        manifest = Path(manifest)
        target = digest(manifest)
        require(target == expected['manifest.json'] and
                (manifest.resolve() != DEFAULT or target == COMPACT_SHA256), 'Different reference manifest')
    check_compact(expected)
    data = load_manifest(refs / 'manifest.json')
    require(all(data['taxonomy'][name] == expected[name] for name in TAXONOMY), 'Wrong taxonomy release')
    sources = receipt.get('sources')
    require(isinstance(sources, dict) and set(sources) == {r['assembly'] for r in data['sources']},
            'Wrong source list')
    for stats in sources.values():
        require(isinstance(stats, dict) and all(type(n) is int and n >= 0 for n in stats.values())
                and stats.get('pairs', 0) > 0 and stats.get('bases', 0) >= 300 * stats['pairs']
                and stats.get('read') == stats['pairs'] + sum(n for k, n in stats.items() if k.endswith('_excluded')),
                'Inconsistent reference counts')
    return receipt


def check_external_pair(panels, suffix, tree):
    """External protein and nucleotide collections may have different subject IDs."""
    parent = set()
    for panel in ('base', 'broad'):
        name = panel + '.' + suffix
        seen, labels, bases = set(), set(), 0
        for header, seq in proteins(panels / name):
            require(header and header.isprintable(), f'Bad header in {name}')
            if suffix == 'faa':
                ident, taxid = parse_header(header)[:2]
                require(re.fullmatch('[A-Z]+', seq), f'Invalid protein in {name}')
            else:
                ident = header.split()[0]
                tags = [field for field in header.split()[1:] if field.startswith('taxid=')]
                require(not ident.startswith('taxid=') and len(tags) == 1 and re.fullmatch('taxid=[1-9][0-9]*', tags[0])
                        and DNA.fullmatch(seq), f'Invalid nucleotide reference in {name}')
                taxid = int(tags[0][6:])
                bases += len(seq)
                require(bases <= MAX_BASES, 'Reference exceeds the single-index limit')
            require(ident not in seen, f'Repeated identifier in {name}: {ident}')
            seen.add(ident)
            require(tree.path(taxid), f'Unknown taxid in {name}: {taxid}')
            labels.add(tree.label(taxid))
            key = hashlib.sha256((header + '\n' + seq).encode()).digest()
            if panel == 'base':
                parent.add(key)
            else:
                parent.discard(key)
        require(len(labels - {None}) >= 2, f'Need two mapped lineages in {name}')
        if panel == 'base':
            size = len(seen)
    require(not parent and len(seen) > size, f'broad.{suffix} must extend base.{suffix} without changes')


def check_references(panels, taxonomy=None, manifest=None):
    """Validate an existing pair before running searches. No network or writes."""
    panels = Path(panels)
    taxonomy = Path(taxonomy) if taxonomy else panels
    paths = {name: panels / name for name in COMPACT_FASTA}
    paths.update({name: taxonomy / name for name in TAXONOMY})
    for path in paths.values():
        require(path.is_file(), f'Missing reference file: {path}')
    if manifest or (panels / 'receipt.json').exists() or (panels / 'manifest.json').exists():
        result = verify(panels, manifest)
        if taxonomy != panels:
            require(all(digest(paths[k]) == result['output_sha256'][k] for k in TAXONOMY),
                    'Taxonomy differs from the reference build')
        return result
    hashes = {k: digest(p) for k, p in paths.items()}
    tree = Taxonomy(paths['nodes.dmp'], paths['merged.dmp'])
    for suffix in ('faa', 'fna'):
        check_external_pair(panels, suffix, tree)
    require(all(digest(p) == hashes[k] for k, p in paths.items()), 'Reference changed during validation')
    return dict(schema='cladeweave-external-v1', output_sha256=hashes, groups_sha256=digest(DEFAULT_GROUPS))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    make = commands.add_parser('build', help='Build from the compact NCBI panel or a pinned manifest')
    make.add_argument('--out', type=Path, required=True, help='New reference directory')
    make.add_argument('--inputs', type=Path, help='Offline root with ASSEMBLY/cds_from_genomic.fna.gz')
    make.add_argument('--manifest', type=Path, help='Custom JSON source manifest (default compact.json)')
    make.add_argument('--taxonomy', type=Path, help='Taxdump folder (default manifest directory)')
    audit = commands.add_parser('verify', help='Check a saved reference directory without downloading')
    audit.add_argument('--refs', dest='panels', type=Path, required=True)
    audit.add_argument('--taxonomy', type=Path, help='Separate taxdump folder for external panels')
    audit.add_argument('--manifest', type=Path, help='Also require this exact manifest')
    args = vars(parser.parse_args())
    action = args.pop('action')
    try:
        result = build(**args) if action == 'build' else check_references(**args)
        print(json.dumps(result, indent=2, sort_keys=True))
    except (ValueError, OSError, EOFError, KeyError, IndexError, TypeError, zlib.error,
            subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
