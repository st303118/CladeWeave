"""Reproduce the public benchmark. Use an empty work directory outside the source tree."""
import argparse
import csv
import json
from pathlib import Path
import os
import shutil
import subprocess
import sys
P=Path(__file__).resolve().parent
S=P.parents[1]
PY=[sys.executable,'-B']

def run(*args,cwd=None,save=None):
    if save:
        with save.open('x') as out:subprocess.run(args,check=True,cwd=cwd,stdout=out)
    else:subprocess.run(args,check=True,cwd=cwd)

def test(out,inputs,lengths,previous,tax,threads,download,stage):
    if threads<4:raise ValueError('Provide at least 4 CPUs')
    os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    n=str(threads)
    if stage in ('all','lineage'):
        out.mkdir(exist_ok=False,parents=True)
        if download:
            for f in ('sources','competitors','anchors'):
                run(*PY,P/'fetch.py',P/(f+'.tsv'),inputs)
        b=out/'blind'
        panel=out/'panel'
        run(*PY,P/'make.py',inputs,lengths,b)
        run(*PY,P/'audit_queries.py',inputs,lengths,b,save=out/'queries.audit.json')
        run(*PY,P/'panel.py',previous,tax,b,panel,inputs)
        run(*PY,P/'audit_panel.py',tax,b,panel,save=out/'panel.audit.json')
        for arm in ('base','broad'):
            db=out/(arm+'_index')
            run(*PY,S/'search.py','index','--proteins',panel/(arm+'.faa'),'--out',db,'--threads',n)
            run(*PY,S/'annotate.py','--mode','both','--target','Rhodophyta','--fasta',b/'query.fa','--db',db,
                '--nucleotide',panel/(arm+'.fna'),'--nodes',tax/'nodes.dmp','--merged',tax/'merged.dmp',
                '--threads',n,'--out',out/arm)
        args=['--base',out/'base','--broad',out/'broad']
        run(*PY,S/'transfer.py',*args,'--out',out/'pair')
        run(*PY,S/'review_channels.py',*args,'--comparison',out/'pair','--out',out/'review')
        run(*PY,P/'anchors.py',inputs,out/'anchor')
        run(*PY,S/'nucleotide.py','--fasta',b/'query.fa','--reference',out/'anchor/reference.fa',
            '--out',out/'anchor_map','--threads',n)
        run(*PY,S/'origin.py',*args,'--fasta',b/'query.fa','--anchors',out/'anchor_map',
            '--reference',out/'anchor/reference.fa','--species',out/'anchor/species.tsv','--out',out/'profile')
        run(*PY,P/'mode_check.py',b,out,save=out/'mode_check.json')
        run(*PY,P/'metrics.py',b,out/'queries.audit.json',out,out/'profile',out/'results')
    if stage in ('all','expression'):
        sim=out/'sim'
        red=out/'red'
        run(*PY,P/'templates.py',inputs,out/'blind',sim)
        workers=str(min(6,threads//4))
        run('Rscript','--vanilla',P/'simulate.R','ids.tsv',cwd=sim)
        run(*PY,P/'quantify.py',workers,cwd=sim)
        red.mkdir()
        for file in ('complete.fa','effects.tsv'):shutil.copyfile(sim/file,red/file)
        run('Rscript','--vanilla',P/'red_response.R',cwd=red)
        run(*PY,P/'red_response.py',workers,cwd=red)
        with (out/'profile/catalog.tsv').open() as f:cat={row['transcript_id']:row for row in csv.DictReader(f,delimiter='\t')}
        with (sim/'ids.tsv').open() as f:ids=[r['id'] for r in csv.DictReader(f,delimiter='\t') if r['id'] in cat]
        with (out/'selection.tsv').open('x') as f:
            w=csv.DictWriter(f,fieldnames='transcript_id channel primary species_taxid'.split(),extrasaction='ignore',delimiter='\t',lineterminator='\n')
            w.writeheader()
            for k in ids:w.writerow(cat[k])
        run('Rscript','--vanilla',P/'benchmark.R',sim,red,out/'selection.tsv',out/'de',str(min(6,threads)))
        run(*PY,P/'expression_metrics.py',sim,red,out/'de',out/'results',out/'diagnostics')
        print((out/'diagnostics/decision.json').read_text())

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('out','inputs','lengths','previous','tax'):
        parser.add_argument('--'+name,type=lambda s:Path(s).resolve(),required=True)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--stage',choices=('all','lineage','expression'),default='all')
    parser.add_argument('--download',action='store_true')
    test(**vars(parser.parse_args()))
