"""Rebuild the public species test with local references and aligners."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[2]


def call(script,*args,log=None):
    subprocess.run([sys.executable,'-B',str(ROOT/script),*map(str,args)],stdout=log,check=True)


def replay(inputs,original,tax,out,threads):
    if threads<1:raise ValueError('Set a positive thread count')
    out.mkdir(parents=True,exist_ok=False)
    panel=out/'panel'
    call('community/transfer/prepare.py',inputs,original,tax,panel)
    with (out/'audit.json').open('x') as f:
        call('community/transfer/verify.py',inputs,tax,panel,log=f)
    for arm in ['base','broad']:
        index=out/(arm+'_index')
        call('search.py','index','--proteins',panel/(arm+'.faa'),'--out',index,'--threads',threads)
        call('annotate.py','--mode','both','--target','Rhodophyta','--db',index,'--fasta',panel/'queries.fa',
             '--threads',threads,'--nucleotide',panel/(arm+'.fna'),'--nodes',tax/'nodes.dmp','--merged',tax/'merged.dmp',
             '--out',out/arm)
        call('sensitive.py','--fasta',panel/'queries.fa','--baseline',out/arm,'--out',out/(arm+'_sensitive'))
    call('transfer.py','--base',out/'base','--broad',out/'broad','--out',out/'profile')
    call('review_channels.py','--base',out/'base','--broad',out/'broad','--comparison',out/'profile','--out',out/'review')
    for split in ['development','confirmation','all']:
        call('community/transfer/score_transfer.py',out,out/'profile',split,out/split)
        call('community/transfer/summarize.py',out/split,out/'review',out/split/'channels')
    call('community/transfer/stability.py',out/'confirmation')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for option in ('inputs','original','tax','out'):cli.add_argument('--'+option,required=True,type=Path)
    cli.add_argument('--threads',type=int,default=10)
    replay(**vars(cli.parse_args()))
