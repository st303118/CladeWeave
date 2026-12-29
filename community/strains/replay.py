"""Reproduce the strain-panel and known-effect tests in a new directory."""
import argparse,runpy
import subprocess
import shutil
import concurrent.futures
from data import *

S=HERE8.parents[1]
def run(*args,cwd=None,out=None):
    if out:
        with out.open('x') as f:subprocess.run(args,cwd=cwd,stdout=f,check=True)
    else:subprocess.run(args,cwd=cwd,check=True)

def fetch_cds(root,manifest):
    # Several older benchmarks also have modules named fetch.
    get=runpy.run_path(str(HERE8.parent/'origin/fetch.py'))['get']
    with concurrent.futures.ThreadPoolExecutor(3) as ex:
        list(ex.map(get,[(root,dict(e,group='decoy')) for e in read(manifest)]))

def parent_panel(work,root,previous,tax,download):
    old=HERE8.parent/'relatives'
    if download:fetch_cds(root,old/'sources.tsv')
    py=[sys.executable,'-B']
    blind=work/'prior_queries'
    panel=work/'prior_panel'
    run(*py,old/'data.py',root,blind)
    run(*py,old/'sources_check.py',root,blind,out=work/'prior.sources.json')
    run(*py,old/'mask.py',previous,tax,blind,panel)
    run(*py,old/'audit_panel.py',tax,blind,panel,out=work/'prior.audit.json')
    require(digest(panel/'panel.json')==digest(old/'audit/panel.json'),'Previous panel identity')
    return panel

def step(work,root,previous,tax,threads,download,test):
    require(threads>=4,'Provide at least 4 CPUs')
    py=[sys.executable,'-B']
    work.mkdir(parents=True)
    if download:fetch_cds(root,catalog(test))
    blind=work/'blind'
    assemble(root,blind,test)
    run(*py,HERE8/'sources_check.py',root,blind,*(['--heldout'] if test else []),out=work/'source.audit.json')
    panel=work/'panel'
    run(*py,HERE8/'mask.py',previous,tax,blind,panel)
    run(*py,HERE8/'audit_panel.py',tax,blind,panel,out=work/'panel.audit.json')
    for arm in ['base','broad']:
        idx=work/(arm+'_index')
        run(*py,S/'search.py','index','--proteins',panel/(arm+'.faa'),'--out',idx,'--threads',str(threads))
        run(*py,S/'annotate.py','--mode','both','--target','stramenopiles','--fasta',blind/'query.fa','--db',idx,
            '--nucleotide',panel/(arm+'.fna'),'--nodes',tax/'nodes.dmp','--merged',tax/'merged.dmp',
            '--out',work/arm,'--threads',str(threads))
    opts=['--base',work/'base','--broad',work/'broad']
    run(*py,S/'transfer.py',*opts,'--out',work/'pair')
    run(*py,S/'review_channels.py',*opts,'--comparison',work/'pair','--out',work/'review')
    run(*py,HERE8/'modes.py',blind,work,out=work/'modes.json')
    panels=work/'panels'
    run(*py,HERE8/'panels.py',root,panels)
    for side in ['first','second']:
        panel=panels/side
        run(*py,S/'nucleotide.py','--fasta',blind/'query.fa','--reference',panel/'reference.fa','--out',panel/'map','--threads',str(threads))
        run(*py,S/'strain_support.py','collect',blind/'query.fa',panel,work/side)
    comp=work/'comparison'
    if test:
        train=work.parent/'development'
        run(*py,S/'calibrate_strains.py','train',train/'first',train/'second',train/'comparison/joint',train/'blind/truth.tsv',
            work/'policy','--calibration-fasta',train/'blind/query.fa','--holdout-fasta',blind/'query.fa')
        run(*py,HERE8/'test_set.py',work,blind,work/'first',work/'second',work/'policy/policy.json',comp)
    else:
        run(*py,HERE8/'compare.py',work,blind,work/'first',work/'second',comp)
    sim=work/'sim'
    sim.mkdir()
    for f in ['pool.fa','truth.tsv']:shutil.copyfile(blind/f,sim/f)
    run('Rscript','--vanilla',HERE8/('design_holdout.R' if test else 'design.R'),cwd=sim)
    run(*py,HERE8/'fragments.py',str(min(6,threads//4)),*(['--heldout'] if test else []),cwd=sim)
    fit=work/'fit'
    fit.mkdir()
    run('Rscript','--vanilla',HERE8/'fit.R',comp/'labels.tsv',sim,str(min(10,threads-1)),cwd=fit)
    run(*py,HERE8/'score_strains.py',comp,sim,fit,work/'results')

def replay(work,root,previous,tax,threads,download,from_origin=False):
    work.mkdir(parents=True)
    if from_origin:previous=parent_panel(work,root,previous,tax,download)
    for name in ['development','heldout']:
        step(work/name,root,previous,tax,threads,download,name=='heldout')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ('work','inputs','previous','taxonomy'):
        p.add_argument('--'+flag,required=True,type=Path)
    p.add_argument('--download',action='store_true')
    p.add_argument('--from-origin',action='store_true',help='Construct the earlier relatives panel from the origin panel given by --previous')
    p.add_argument('--threads',type=int,default=8)
    a=p.parse_args()
    replay(a.work.resolve(),a.inputs.resolve(),a.previous.resolve(),a.taxonomy.resolve(),a.threads,a.download,a.from_origin)
