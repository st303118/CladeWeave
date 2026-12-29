"""Use only study counts. Source-bin models are comparison fits, never classifier inputs."""
from study import *
import concurrent.futures,subprocess
def run(data,out,threads):
    require(threads>=1,'Threads')
    workers=1 if threads<3 else 2
    samples,counts=data/'samples.tsv',data/'counts.tsv'
    design=list(read(samples))
    require([s['condition'] for s in design]==['48hr']*3+['72hr']*3,'Wrong sample order')
    sources=list(read(data/'sources.tsv'))
    require([r['id'] for r in sources]==[r['id'] for r in read(counts)],'Source mismatch')
    out.mkdir()
    lengths=out/'unit.tsv'
    write_tsv(lengths,['id',*[r['sample'] for r in design]],([r['id']]+[1]*6 for r in sources))
    def task(job):
        arm,rank,mode=job
        path=out/('_'.join(job))
        if arm=='source':
            path.mkdir()
            labels=path/'labels.tsv'
            write_tsv(labels,['id','channel','group'],([r['id'],'primary' if r[rank] else 'unresolved',r[rank]] for r in sources))
            subprocess.run(['Rscript','--vanilla',de.MODEL,labels,samples,counts,lengths,path/'fit',str(workers)],check=True)
            de.results(path/'fit',mode,rank,path,'48hr')
            de.save(path/'run.json',dict(rank=rank,mode=mode,role='source_bin_control',
                inputs=dict(samples=digest(samples),counts=digest(counts),lengths=digest(lengths),model=digest(de.MODEL),
                    driver=digest(Path(__file__)),sources=digest(data/'sources.tsv')),
                outputs={str(p.relative_to(path)):digest(p) for p in path.rglob('*') if p.is_file()}))
        else:
            taxid=FOCAL[rank] if mode=='focal' else None
            if taxid and not any(r[rank]==taxid for r in read(data/arm/'assignments.tsv')):
                path.mkdir()
                de.save(path/'skipped.json',dict(rank=rank,taxid=taxid,reason='No focal membership'))
                return
            de.fit(data/arm,rank,mode,samples,counts,lengths,path,taxid=taxid,workers=workers)
        print(path.name,flush=True)
    jobs=[(a,r,m) for a in ['source','standard','guarded'] for r in FOCAL
        for m in (['exploratory'] if a=='source' else ['exploratory','focal'])]
    with concurrent.futures.ThreadPoolExecutor(min(5,max(1,threads//(workers+1)))) as pool:list(pool.map(task,jobs))
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
