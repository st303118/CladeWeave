"""Replay the archived benchmarks offline, then check current public-study inputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CHECKS = ['origin', 'relatives', 'strains', 'lineage', 'field', 'coverage', 'fine', 'raw']
FROZEN = ('lineage_de.py', 'lineage_fit.R', 'raw_assembly.py', 'raw_quant.py', 'raw_workflow.py', 'report_de.py')


def prepare_archive(dest, root=ROOT):
    """Keep historical source checks exact without replacing any live module."""
    pins = json.loads((root/'community/raw/checksums.json').read_text())
    for name in FROZEN:
        data = (root/'archive/0.12.0-dev'/(name+'.snapshot')).read_bytes()
        if hashlib.sha256(data).hexdigest() != pins[name]:
            raise ValueError(f'Archived source does not match the original checksum for {name}')
        (dest/name).write_bytes(data)
    for src in root.iterdir():
        if src.suffix in {'.py', '.R', '.tsv'} and src.name not in FROZEN and src.is_file():
            shutil.copyfile(src, dest/src.name)
    (dest/'tests').mkdir()
    shutil.copyfile(root/'tests/test_guarded.py', dest/'tests/test_guarded.py')
    shutil.copytree(root/'community', dest/'community', symlinks=True,
                    ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))


def check(search_tools=False):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    env.pop('PYTHONPATH', None)

    def launch(*args, cwd=ROOT):
        subprocess.run([sys.executable, '-B', *args], check=True, cwd=cwd, env=env)

    if search_tools:
        for tool in ['diamond', 'minimap2']:
            if not shutil.which(tool):
                raise SystemExit('Missing '+tool)
        env['DIAMOND'] = shutil.which('diamond')
        launch('-m', 'unittest', 'discover', '-s', 'tests')
    with tempfile.TemporaryDirectory() as temp:
        archive = Path(temp)
        launch('envrna.py', '--mode', 'focal', '--target', 'red_algae', '--fasta', 'examples/assembly.fa',
               '--evidence', 'examples/calls.tsv', '--target-hits', 'examples/hits.tsv', '--out', archive/'demo')
        prepare_archive(archive)
        print('Replaying eight archives with their original source checksums.', flush=True)
        for folder in CHECKS:
            launch(archive/'community'/folder/'verify.py', cwd=archive)
    launch('community/raw/compare_platform.py', '--check-inputs')
    print('Archived checks complete. No archived reads were reprocessed or public models refitted.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--search-tools', action='store_true', help='Also run the test suite with DIAMOND and minimap2 on PATH')
    check(**vars(ap.parse_args()))
