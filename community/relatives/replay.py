"""Reproduce the species-withdrawal and known-effect tests in a new directory."""
import argparse
import subprocess
import shutil
import concurrent.futures
from data import *

S=HERE7.parents[1]
def run(*args,cwd=None,out=None):
    if out:
        with out.open('x') as f:subprocess.run(args,cwd=cwd,stdout=f,check=True)
    else:subprocess.run(args,cwd=cwd,check=True)

def replay(work,root,previous,tax,threads,download):
    require(threads>=4,'Provide at least 4 CPUs')
    py=[sys.executable,'-B']
    work.mkdir(parents=True)
    if download:
        import fetch
        with concurrent.futures.ThreadPoolExecutor(3) as ex:
            list(ex.map(fetch.get,[(root,dict(e,group='decoy')) for e in read(HERE7/'sources.tsv')]))
    blind=work/'blind'
    assemble(root,blind)
    run(*py,HERE7/'sources_check.py',root,blind,out=work/'source.audit.json')
    panel=work/'panel'
    run(*py,HERE7/'mask.py',previous,tax,blind,panel)
    run(*py,HERE7/'audit_panel.py',tax,blind,panel,out=work/'panel.audit.json')
    for arm in ['base','broad']:
        idx=work/(arm+'_index')
        run(*py,S/'search.py','index','--proteins',panel/(arm+'.faa'),'--out',idx,'--threads',str(threads))
        run(*py,S/'annotate.py','--mode','both','--target','Rhodophyta','--fasta',blind/'query.fa','--db',idx,
            '--nucleotide',panel/(arm+'.fna'),'--nodes',tax/'nodes.dmp','--merged',tax/'merged.dmp',
            '--out',work/arm,'--threads',str(threads))
    opts=['--base',work/'base','--broad',work/'broad']
    run(*py,S/'transfer.py',*opts,'--out',work/'pair')
    run(*py,S/'review_channels.py',*opts,'--comparison',work/'pair','--out',work/'review')
    run(*py,HERE7/'modes.py',blind,work,out=work/'modes.json')
    for tag,drop,dest in [('anchor','none','standard'),('withdraw','267566','removed'),('plus','','extended')]:
        p=work/tag
        if tag=='plus':
            if not download:require((root/'GCA_030544225.1/genomic.fna.gz').is_file(),'Missing extra genome, use --download')
            run(*py,HERE7/'extra.py','add',root,work/'anchor',p)
        else:anchors(root,p,drop)
        run(*py,S/'nucleotide.py','--fasta',blind/'query.fa','--reference',p/'reference.fa','--out',work/(tag+'_map'),'--threads',str(threads))
        run(*py,HERE7/'calls.py','call',work,blind,p,work/dest)
    comp=work/'comparison'
    run(*py,HERE7/'calls.py','join',work,blind,work/'standard',work/'removed',comp)
    run(*py,HERE7/'extra.py','compare',comp,work/'extended',work/'extra_calls.tsv')
    sim=work/'sim'
    sim.mkdir()
    for f in ['pool.fa','truth.tsv']:shutil.copyfile(blind/f,sim/f)
    run('Rscript','--vanilla',HERE7/'design.R',cwd=sim)
    run(*py,HERE7/'fragments.py',str(min(6,threads//4)),cwd=sim)
    fit=work/'fit'
    fit.mkdir()
    run('Rscript','--vanilla',HERE7/'fit.R',comp/'labels.tsv',sim,str(min(10,threads-1)),cwd=fit)
    run(*py,HERE7/'score_relatives.py',comp,sim,fit,work/'results')
    from verify import extras,save
    save(work/'results/extra_reference.tsv',extras(comp,work/'extra_calls.tsv'))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ('work','inputs','previous','taxonomy'):
        p.add_argument('--'+flag,required=True,type=Path)
    p.add_argument('--download',action='store_true')
    p.add_argument('--threads',type=int,default=8)
    a=p.parse_args()
    replay(a.work.resolve(),a.inputs.resolve(),a.previous.resolve(),a.taxonomy.resolve(),a.threads,a.download)
