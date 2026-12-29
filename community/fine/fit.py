"""Fit each study separately, with a source-bin comparator and a shared-offset diagnostic."""
from panel import *
from envrna import write_tsv
import fit_diagnostic as audit,concurrent.futures,subprocess,shutil

def fit(root,study,out,workers):
    require(1<=workers<=12,'Workers')
    spec=de.load(HERE/'protocol.json')
    target=spec['groups'][study]
    data=root/study
    samples,counts=data/'samples.tsv',data/'counts.tsv'
    design=list(read(samples))
    sources={r['id']:r for r in read(root/'labels.tsv') if r['source']==study}
    ids=[r['id'] for r in read(counts)]
    require(ids==list(sources) and all(r['family']==target['family'] for r in sources.values()),'Sample linkage')
    sizes={'TAIR':(8,'water','ethanol'),'HS2':(3,'freshwater','marine')}
    n,a,b=sizes[study]
    require([s['condition'] for s in design]==[a]*n+[b]*n,'Study design')
    out.mkdir()
    cohort=out/'cohort'
    cohort.mkdir()
    for p in [samples,counts]:shutil.copyfile(p,cohort/p.name)
    write_tsv(cohort/'sources.tsv',['id','family'],([k,target['family']] for k in ids))
    lengths=out/'unit.tsv'
    write_tsv(lengths,['id',*[s['sample'] for s in design]],([k]+[1]*len(design) for k in ids))
    jobs=[('source','family','focal')]
    groups={}
    for arm in spec['panels']:
        for policy in ['standard','fine']:
            source=root/arm/(policy+'.tsv')
            rows=[r for r in read(source) if r['id'] in sources]
            require([r['id'] for r in rows]==ids,'Wrong subset')
            key=arm+'_'+policy
            p=cohort/key
            p.mkdir()
            write_tsv(p/'assignments.tsv',de.FIELDS,([r[c] for c in de.FIELDS] for r in rows))
            de.save(p/'run.json',dict(version=de.VERSION,queries=len(ids),source=digest(source),output=digest(p/'assignments.tsv')))
            for rank,t in target.items():
                groups[key,rank]=sum(r[rank]==t for r in rows)
                jobs.extend((key,rank,k) for k in ['focal','exploratory'])
    def run(job):
        key,rank,mode=job
        d=out/'_'.join(job)
        t=target[rank] if mode=='focal' else None
        if key=='source':
            d.mkdir()
            write_tsv(d/'labels.tsv',['id','channel','group'],([k,'primary',t] for k in ids))
            subprocess.run(['Rscript','--vanilla',de.MODEL,d/'labels.tsv',samples,counts,lengths,d/'fit','1'],check=True)
            de.results(d/'fit',mode,rank,d,a)
        elif t and not groups[key,rank]:
            d.mkdir()
            de.save(d/'skipped.json',dict(rank=rank,taxid=t,reason='No focal membership'))
        else:de.fit(cohort/key,rank,mode,samples,counts,lengths,d,t,1)
        print(d.name,flush=True)
    with concurrent.futures.ThreadPoolExecutor(workers) as ex:list(ex.map(run,jobs))
    tests=[]
    for key,rank,mode in jobs:
        if rank=='family' and mode=='focal':
            p=out/('_'.join((key,rank,mode)))/'fit/groups.tsv'
            if p.is_file() and any(r['fitted']=='1' for r in read(p)):tests.append((key,rank,target[rank]))
    require(tests and tests[0][0]=='source','No source-bin comparator')
    audit.audit(cohort,out/'diagnostics',tests,workers)
    de.save(out/'manifest.json',dict(study=study,jobs=jobs,audits=tests,code={p.name:digest(p) for p in [Path(__file__),de.MODEL,S/'model_audit.R',Path(de.__file__),Path(audit.__file__),HERE/'protocol.json']},
        files={str(p.relative_to(out)):digest(p) for p in out.rglob('*') if p.is_file()}))
if __name__=='__main__':fit(Path(sys.argv[1]),sys.argv[2],Path(sys.argv[3]),int(sys.argv[4]))
