"""Repeat the mixture challenge on local public data. Never reuse study queries."""
import argparse,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
def run(path,*args,log=None):
    subprocess.run([sys.executable,'-B',str(ROOT/path),*map(str,args)],stdout=log,check=True)

def replay(inputs,lengths,field,previous,tax,out,threads):
    if threads<1:raise ValueError('Positive thread count required')
    out.mkdir(exist_ok=False,parents=True)
    panel=out/'panel'
    blind=out/'blind'
    run('community/mixtures/make.py',inputs,lengths,field,blind)
    with (out/'queries.audit.json').open('x') as f:
        run('community/mixtures/audit_queries.py',inputs,lengths,field,blind,log=f)
    run('community/mixtures/mask.py',previous,tax,blind,panel)
    with (out/'panel.audit.json').open('x') as f:
        run('community/mixtures/audit_panel.py',tax,blind,panel,log=f)
    for arm in ('base','broad'):
        index=out/(arm+'_index')
        run('search.py','index','--proteins',panel/(arm+'.faa'),'--out',index,'--threads',threads)
        run('annotate.py','--mode','both','--target','Rhodophyta','--fasta',blind/'query.fa','--db',index,
            '--nucleotide',panel/(arm+'.fna'),'--nodes',tax/'nodes.dmp','--merged',tax/'merged.dmp',
            '--threads',threads,'--out',out/arm)
    opts=['--base',out/'base','--broad',out/'broad']
    run('transfer.py',*opts,'--out',out/'pair')
    run('review_channels.py',*opts,'--comparison',out/'pair','--out',out/'review')
    with (out/'standalone.json').open('x') as f:
        run('community/mixtures/standalone.py',blind,out,log=f)
    run('community/mixtures/evaluate.py',blind,out/'queries.audit.json',out,out/'results')
    run('community/mixtures/stability.py',out/'results',out/'diagnostics')
    run("community/mixtures/trace.py",out/"results",out,out/"errors")

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('inputs','lengths','field','previous','tax','out'):p.add_argument('--'+name,required=True,type=Path)
    p.add_argument('--threads',type=int,default=15)
    replay(**vars(p.parse_args()))
