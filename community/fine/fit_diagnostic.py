"""Refit fixed study groups and compare their raw probabilities on the same rows."""
from panel import *
from envrna import write_tsv
import subprocess,concurrent.futures
def audit(cohort,root,tests,workers):
    samples=cohort/'samples.tsv'
    names=[r['sample'] for r in read(samples)]
    counts=cohort/'counts.tsv'
    root.mkdir()
    unit=root/'unit.tsv'
    write_tsv(unit,['id',*names],([r['id']]+[1]*len(names) for r in read(counts)))
    def run(task):
        arm,rank,t=task
        stem=arm+'_'+rank+'_'+t
        labels=root/(stem+'.labels.tsv')
        if arm=='source':
            v=([r['id'],'primary' if r[rank]==t else 'unresolved',t if r[rank]==t else ''] for r in read(cohort/'sources.tsv'))
        else:v=de.labels(cohort/arm,rank,'focal',t)
        write_tsv(labels,['id','channel','group'],v)
        subprocess.run(['Rscript','--vanilla',S/'model_audit.R',samples,labels,counts,unit,t,root/(stem+'.tsv')],check=True)
    with concurrent.futures.ThreadPoolExecutor(workers) as ex:list(ex.map(run,tests))
CORAL=[('source','class','2864'),('standard','class','2864'),('standard','order','89954'),('standard','phylum','6073')]
if __name__=='__main__':audit(Path(sys.argv[1]),Path(sys.argv[2]),CORAL,4)
