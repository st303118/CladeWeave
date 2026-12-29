"""Recreate the lineage comparison or refit it from the shipped Salmon estimates."""
import argparse,runpy,shutil
from compare import *
from check_inputs import check
from lineage_review import review
from evaluate_lineage import recount

def collect(inputs):
    get=runpy.run_path(str(HERE9.parent/'origin/fetch.py'))['get']
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        list(pool.map(get,[(inputs,dict(e,group='decoy')) for e in sources()]))

def split(evidence,sets):
    rows=list(read(evidence/'assignments.tsv'))
    truth=list(read(evidence/'truth.tsv'))
    require(len(truth)==len(rows)==5760 and [r['id'] for r in truth]==[r['id'] for r in rows],'Bad labels')
    for j in '12':
        d=sets/j
        d.mkdir(parents=True)
        sub=[v for v,t in zip(rows,truth) if t['trial']==j]
        write_tsv(d/'assignments.tsv',de.FIELDS,(r.values() for r in sub))
        de.save(d/'run.json',dict(version=de.VERSION,output=digest(d/'assignments.tsv'),queries=len(sub)))
        for rank in PLAN['ranks']:
            write_tsv(d/(rank+'.tsv'),['id','channel','group'],([r['id'],'primary',r[rank]] for r in truth if r['trial']==j))

def models(evidence,sets,work,threads):
    runs=work/'fits'
    run(sets,evidence/'sim',runs,threads)
    changes=[]
    for d in sorted(runs.iterdir()):
        j,rank,mode=d.name.split('_')
        dest=evidence/'models'/d.name
        dest.mkdir(parents=True)
        shutil.copyfile(d/'de.tsv',dest/'de.tsv')
        shutil.copyfile(d/'fit/groups.tsv',dest/'groups.tsv')
        if mode!='known':
            sim=evidence/'sim'/j
            sub=work/'review'/d.name
            review(d,sets/j,sim/'samples.tsv',sim/'NumReads.tsv',sub)
            for r in read(sub/'changes.tsv'):changes.append([j,mode,*r.values()])
    write_tsv(evidence/'subgroups.tsv','trial mode rank taxid finer_rank subgroup status baseline contrast median_baseline median_contrast difference_pp'.split(),changes)
    with staging(work/'scores') as tmp:recount(evidence,tmp)

def replay(work,threads,refit=False,inputs=None,taxonomy=None,download=False):
    require(threads>=1,'Invalid threads')
    work.mkdir(parents=True)
    sets=work/'sets'
    evidence=work/'evidence'
    if refit:
        require(not inputs and not taxonomy and not download,'Refit uses existing estimates only')
        shutil.copytree(HERE9/'evidence',evidence,ignore=shutil.ignore_patterns('models','subgroups.tsv'))
        split(evidence,sets)
    else:
        require(inputs and taxonomy and threads>=4,'Provide inputs, taxonomy and >=4 threads')
        if download:collect(inputs)
        evidence.mkdir()
        py=[sys.executable,'-B']
        blind=work/'blind'
        panel=work/'panel'
        draw(inputs,blind)
        references(inputs,panel)
        audit=check(inputs,blind,panel,taxonomy)
        de.save(evidence/'source.audit.json',audit)
        for k in ('truth.tsv','draw.json'):shutil.copyfile(blind/k,evidence/k)
        shutil.copyfile(panel/'panel.json',evidence/'panel.json')
        runroot=work/'classification'
        subprocess.run([*py,S/'classify.py','--mode','both','--target','stramenopiles','--panels',panel,'--taxonomy',taxonomy,
                        '--threads',str(threads),'--fasta',blind/'query.fa','--out',runroot],check=True)
        with (evidence/'modes.json').open('x') as f:
            subprocess.run([*py,HERE9/'modes.py',blind,runroot],check=True,stdout=f)
        assignments=work/'ranks'
        de.assign(runroot,taxonomy,assignments)
        shutil.copyfile(assignments/'assignments.tsv',evidence/'assignments.tsv')
        prepare(assignments,blind,sets)
        for j in '12':
            d=blind/j
            subprocess.run(['Rscript','--vanilla',HERE9/'simulate.R',j],cwd=d,check=True)
            subprocess.run([*py,HERE9/'simulate.py',j,str(min(6,threads//4))],cwd=d,check=True)
            target=evidence/'sim'/j
            target.mkdir(parents=True)
            for stem in ['NumReads','EffectiveLength','samples','effects','mapping','planted']:
                shutil.copyfile(d/(stem+'.tsv'),target/(stem+'.tsv'))
    models(evidence,sets,work,threads)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',required=True,type=Path)
    p.add_argument('--inputs',type=Path)
    p.add_argument('--taxonomy',type=Path)
    p.add_argument('--download',action='store_true')
    p.add_argument('--refit',action='store_true')
    p.add_argument('--threads',type=int,default=8)
    args=vars(p.parse_args())
    replay(**{k:v.resolve() if isinstance(v,Path) else v for k,v in args.items()})
