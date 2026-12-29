"""Score a previously unseen collection with a fixed species eligibility file."""
from data import *
import calibrate_strains
from compare import evaluate

def join(root,blind,first,second,policy,out):
    with staging(out) as d:
        raw=d/'raw'
        evaluate(root,blind,first,second,raw)
        calibrate_strains.apply(first,second,raw/'joint',policy,d/'decision')
        rows=list(read(raw/'predictions.tsv'))
        checked=list(read(d/'decision/assignments.tsv'))
        require(len(rows)==len(checked)==4880,'Missing decisions')
        arms='first second union screened checked_first checked_multi'.split()
        for r,x in zip(rows,checked):
            require(r['id']==x['id'] and r['expanded']==x['lineage'] and r['channel']==x['channel'],'Wrong transcript')
            for key,parent in [('checked_first','first'),('checked_multi','screened')]:
                require(not x[key] or (x[key]==r[parent] and r['channel']=='primary' and not r['recovery_only']),'New or rescued label')
                r[key]=x[key]
            r['decision']=x['decision']
        write_tsv(d/'predictions.tsv',list(rows[0]),(list(r.values()) for r in rows))
        labels=[[r['id'],r['species'] if r['role']=='represented' else '']+[r[k] for k in arms] for r in rows if r['region']!='chimera']
        require(len(labels)==4800,'DE inputs')
        write_tsv(d/'labels.tsv',['id','known']+arms,labels)
if __name__=='__main__':join(*map(Path,sys.argv[1:]))
