"""Repeat both arms of the public benchmark. No network or study data required."""
from pathlib import Path
import argparse
import sys,subprocess
from panels import build
from challenge import main as challenge
from score import score
from audit import check
from search import require
ROOT=Path(__file__).resolve().parents[1]

def call(script,*args):
    subprocess.run([sys.executable,'-B',str(ROOT/script),*map(str,args)],check=True)

def main(a):
    base=a.out
    tax=a.taxonomy
    prod=a.production
    if not prod.exists():build(a.inputs,a.base,prod)
    else:
        from envrna import digest
        import json
        from fetch import PLAN
        panel=json.loads((prod/'panel.json').read_text())
        require(digest(prod/'panel.faa')==panel['aa'] and digest(prod/'panel.fna')==panel['nt']
                and digest(a.base)==panel['base'] and digest(PLAN)==panel['plan'],'Changed panel')
    challenge(a.inputs,prod,tax,base)
    check(a.inputs,tax,base)
    with (base/'panel.faa').open() as src,(base/'legacy.faa').open('x') as dest:
        keep=False
        for line in src:
            if line.startswith('>'):keep=not line.startswith('>ref|')
            if keep:dest.write(line)
    for arm,db,panel in [('original','original_index','legacy.faa'),('combined','db','panel.faa')]:
        call('search.py','index','--proteins',base/panel,'--out',base/db,'--threads',a.threads)
        opts=['--nucleotide',base/'panel.fna'] if arm=='combined' else []
        call('annotate.py','--fasta',base/'queries.fa','--db',base/db,'--nodes',tax/'nodes.dmp',
             '--merged',tax/'merged.dmp','--mode','both','--target','Rhodophyta','--out',base/arm,
             '--threads',a.threads,*opts)
    score(base,base/'combined',tax,base/'scores')
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for key in ('inputs','production','out','base','taxonomy'):
        cli.add_argument('--'+key,type=Path,required=True)
    cli.add_argument('--threads',type=int,default=4)
    main(cli.parse_args())
