"""Run the archived benchmarks without network access. Optionally require local search tools."""
import argparse
from pathlib import Path
import os,shutil,subprocess,sys,tempfile

ROOT=Path(__file__).resolve().parent
CHECKS=['origin','relatives','strains','lineage','field','coverage','fine','raw']

def check(search_tools=False):
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1')
    def launch(*args):
        subprocess.run([sys.executable,'-B',*args],check=True,cwd=ROOT,env=env)
    if search_tools:
        for tool in ['diamond','minimap2']:
            if not shutil.which(tool):raise SystemExit('Missing '+tool)
        env['DIAMOND']=shutil.which('diamond')
        launch('-m','unittest','discover','-s','tests')
    with tempfile.TemporaryDirectory() as temp:
        launch('envrna.py','--mode','focal','--target','red_algae','--fasta','examples/assembly.fa',
               '--evidence','examples/calls.tsv','--target-hits','examples/hits.tsv','--out',Path(temp)/'demo')
    for folder in CHECKS:launch(ROOT/'community'/folder/'verify.py')
    print('Archived checks complete. No reads were reprocessed and no R models were refitted.')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--search-tools',action='store_true',help='Also run the test suite with DIAMOND and minimap2 on PATH')
    check(**vars(ap.parse_args()))
