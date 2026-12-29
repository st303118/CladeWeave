"""Use identical mixture counts for preselected targets, all groups and true membership."""
from draw import *
import concurrent.futures
import subprocess
import lineage_de as de
PLAN=de.load(HERE9/'protocol.json')

def prepare(ranks,blind,dest):
    manifest=de.load(ranks/'run.json')
    require(manifest['output']==digest(ranks/'assignments.tsv') and manifest['fasta']==digest(blind/'query.fa'),'Incompatible assignments')
    rows=list(read(ranks/'assignments.tsv'))
    used=set()
    with staging(dest) as tmp:
        for j in '12':
            truth=list(read(blind/j/'truth.tsv'))
            keys=[r['id'] for r in truth]
            subset=set(keys)
            subsetrows=[r for r in rows if r['id'] in subset]
            require(not used.intersection(subset) and len(subset)==len(keys)==2880 and
                    [r['id'] for r in subsetrows]==keys,'Wrong mixture')
            used.update(keys)
            d=tmp/j
            d.mkdir()
            write_tsv(d/'assignments.tsv',de.FIELDS,(r.values() for r in subsetrows))
            de.save(d/'run.json',dict(version=de.VERSION,output=digest(d/'assignments.tsv'),queries=len(keys),
                                      parent=digest(ranks/'run.json'),fasta=digest(blind/j/'pool.fa')))
            for rank in PLAN['ranks']:
                # Truth labels never enter a profile or the inferred fits.
                write_tsv(d/(rank+'.tsv'),['id','channel','group'],([r['id'],'primary',r[rank]] for r in truth))
                for mode in ['exploratory','focal']:
                    list(de.labels(d,rank,mode,PLAN['focal'][rank] if mode=='focal' else None))
        require(len(used)==len(rows)==manifest['queries'],'Left-over queries')

def run(inputs,sim,out,threads):
    require(threads>=1,'Workers')
    parallel=min(max(1,threads//3),6)
    workers=min(4,max(1,threads//parallel-1))
    def do(job):
        j,rank,mode=job
        work=out/(j+'_'+rank+'_'+mode)
        data=sim/j
        matrices=[data/f for f in ('samples.tsv','NumReads.tsv','EffectiveLength.tsv')]
        if mode=='known':
            work.mkdir()
            subprocess.run(['Rscript','--vanilla',de.MODEL,inputs/j/(rank+'.tsv'),*matrices,work/'fit',str(workers)],check=True)
            de.results(work/'fit','exploratory',rank,work,'baseline')
        else:
            de.fit(inputs/j,rank,mode,*matrices,work,taxid=PLAN['focal'][rank] if mode=='focal' else None,workers=workers)
        print(work.name,'complete',flush=True)
    out.mkdir()
    jobs=[(j,r,m) for j in '12' for r in PLAN['ranks'] for m in ['exploratory','focal','known']]
    with concurrent.futures.ThreadPoolExecutor(parallel) as pool:list(pool.map(do,jobs))

if __name__=='__main__':
    paths=list(map(Path,sys.argv[2:5]))
    if sys.argv[1]=='prepare':prepare(*paths)
    elif sys.argv[1]=='run':run(*paths,int(sys.argv[5]))
    else:raise ValueError('Expected prepare or run')
