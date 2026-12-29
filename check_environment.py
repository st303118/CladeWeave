"""Check the external programs used by the two CladeWeave example workflows."""
import argparse
import shutil
import subprocess
import sys


def check(raw=False):
    programs = ['diamond', 'minimap2', 'salmon', 'Rscript']
    if raw:
        programs += ['fastp', 'Trinity', 'python3', 'java', 'perl']
    errors = []
    print('CladeWeave Python:', sys.executable)
    for name in programs:
        path = shutil.which(name)
        if path:
            print(name, path)
        else:
            errors.append(f'{name} is missing from PATH')

    def probe(cmd, advice):
        if not shutil.which(cmd[0]):
            return
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        except (OSError, subprocess.TimeoutExpired) as exc:
            errors.append(f'{advice} ({exc})')
            return
        if result.returncode:
            errors.append(advice + '\n' + result.stderr.strip()[-500:])
        elif result.stdout:
            print(result.stdout.strip())

    if raw:
        # Trinity 2.15.2 launches its splice modeler with /usr/bin/env python3.
        probe(['python3', '-c', 'import numpy; print("NumPy", numpy.__version__)'],
              'Trinity needs NumPy in the python3 environment on PATH. '
              'Activate the complete Trinity environment before running the paired-read example.')
    probe(['Rscript', '--vanilla', '-e',
           'for (p in c("DESeq2","edgeR","statmod")) {'
           ' loadNamespace(p); cat(p, as.character(packageVersion(p)), "\\n") }'],
          'Rscript must be able to load DESeq2, edgeR and statmod.')
    if errors:
        raise SystemExit('\n'.join(errors))
    print('Required commands and packages found. Run the example to test them together.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw', action='store_true', help='Also check prerequisites for the Trinity example')
    check(parser.parse_args().raw)
