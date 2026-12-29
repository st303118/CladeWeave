"""Run both standalone modes on the same artificial assembly and six libraries."""
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import lineage_de as de
from raw_quant import verify_library
from raw_workflow import compare_tests
from search import require

TARGET = '9000011'
PYTHON = [sys.executable, '-B']


def check(out, threads):
    require(threads >= 1, 'Use at least one thread')
    require(not out.exists() and not out.is_symlink(), 'Choose a new output directory')
    missing = [name for name in ('diamond', 'minimap2', 'salmon', 'Rscript') if not shutil.which(name)]
    require(not missing, 'Missing programs on PATH: ' + ', '.join(missing))
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    out = out.resolve()
    out.mkdir(parents=True)

    def run(*args):
        cmd = list(map(str, args))
        with (out / 'commands.log').open('a') as log:
            print(shlex.join(cmd), file=log, flush=True)
            subprocess.run(cmd, cwd=out, env=env, check=True, stdout=log, stderr=subprocess.STDOUT)

    run('Rscript', '--vanilla', '-e', 'for (p in c("DESeq2","edgeR","statmod")) print(packageVersion(p))')
    run(*PYTHON, ROOT / 'community/raw/fixture.py', 'inputs')
    inputs = out / 'inputs'
    truth = {r['source']: r for r in de.table(inputs / 'truth.tsv')}
    samples = list(de.table(inputs / 'samples.tsv'))
    require(len(truth) == 76 and len(samples) == 6, 'Unexpected example inputs')
    lengths = {k: len(r['sequence']) for k, r in truth.items()}
    with (out / 'transcripts.fa').open('x') as f:
        for k, r in truth.items():
            print('>' + k, r['sequence'], sep='\n', file=f)
    print('Quantifying all six libraries against 76 artificial transcripts', flush=True)
    run('salmon', 'index', '-t', 'transcripts.fa', '-i', 'index', '-k', 25, '--keepDuplicates', '-p', threads)
    libraries = {}
    with (out / 'samples.tsv').open('x') as f:
        print('sample\tcondition', file=f)
        for r in samples:
            name = r['sample']
            print(name, r['condition'], sep='\t', file=f)
            dest = out / 'quant' / name
            run('salmon', 'quant', '-i', 'index', '-l', 'ISR', '-1', inputs / r['R1'],
                '-2', inputs / r['R2'], '-p', threads, '--validateMappings', '--seqBias', '-o', dest)
            with (inputs / r['R1']).open() as reads:
                pairs = sum(1 for _ in reads) // 4
            libraries[name] = verify_library(dest, lengths, pairs, 'ISR')
    driver = ROOT / 'lineage_de.py'
    run(*PYTHON, driver, 'matrices', '--samples', 'samples.tsv', '--quant', 'quant', '--out', 'matrices')
    calls = {}
    for mode in ('focal', 'exploratory'):
        print('Running', mode, flush=True)
        focal = mode == 'focal'
        folder = out / mode
        folder.mkdir()
        classification = folder / 'classification'
        ranks = folder / 'ranks'
        fit = folder / 'fit'
        run(*PYTHON, ROOT / 'classify.py', '--mode', mode, '--fasta', 'transcripts.fa',
            '--panels', inputs, '--taxonomy', inputs, '--threads', threads, '--out', classification,
            *(['--target', 'green_plants'] if focal else []))
        run(*PYTHON, driver, 'assign', '--classification', classification,
            '--taxonomy', inputs, '--out', ranks)
        reference = {k: r['class'] if r['reference'] == '1' else '' for k, r in truth.items()}
        rows = list(de.table(ranks / 'assignments.tsv'))
        require(len(rows) == len(reference) and {r['id']: r['class'] for r in rows} == reference,
                'Wrong class membership or a reference gap was assigned')
        run(*PYTHON, driver, 'fit', '--mode', mode, '--rank', 'class', '--assignments', ranks,
            '--samples', 'samples.tsv', '--counts', 'matrices/NumReads.tsv',
            '--lengths', 'matrices/EffectiveLength.tsv', '--workers', 1, '--out', fit,
            *(['--taxid', TARGET] if focal else []))
        run(*PYTHON, ROOT / 'report_de.py', '--fit', fit, '--primary', 'QL', '--out', folder / 'report')
        tests = list(de.table(fit / 'de.tsv'))
        expected = {k for k, g in reference.items() if g and (not focal or g == TARGET)}
        require(len(tests) == 2 * len(expected), 'Unexpected test count')
        calls[mode] = {}
        for method in ('QL', 'Wald'):
            subset = [r for r in tests if r['method'] == method]
            require({r['id'] for r in subset} == expected and
                    all(r['taxid'] == reference[r['id']] for r in subset), 'Wrong testing family')
            changes = {k for k in expected if int(truth[k]['effect'])}
            hits = {r['id'] for r in subset if r['significant'] == '1'}
            correct = {r['id'] for r in subset if r['id'] in hits
                       and float(r['log2FoldChange']) * int(truth[r['id']]['effect']) > 0}
            require(correct == changes, f'{mode} {method} missed or reversed a planted change')
            calls[mode][method] = dict(tested=len(subset), correct=len(correct), extra=len(hits - changes))
    for rel in ('classification/summary/transcripts.tsv', 'ranks/assignments.tsv'):
        require((out / 'focal' / rel).read_bytes() == (out / 'exploratory' / rel).read_bytes(),
                'The mode changed a lineage or rank assignment')
    shared = compare_tests(out / 'focal/fit', out / 'exploratory/fit', TARGET)
    require(shared == 72, 'Unexpected number of shared tests')
    result = dict(libraries=libraries, calls=calls, shared_tests=shared)
    (out / 'check.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(calls, indent=2))
    print('Matched', shared, 'target test rows across modes.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--threads', default=4, type=int)
    args = parser.parse_args()
    try:
        check(args.out, args.threads)
    except subprocess.CalledProcessError as exc:
        raise SystemExit(f'{exc}. See {args.out}/commands.log') from exc
