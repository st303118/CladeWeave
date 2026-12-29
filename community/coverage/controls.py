"""Grade the two earlier mixed communities with whole classes absent from both panels."""
from pathlib import Path
import sys
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent/'field'))
import expression as x
from expression import de,require,unique,write,read,truth,PLAN,digest

class ModelPaths:
    def __truediv__(self,key):
        return (HOME.parent/'field/evidence' if key=='ocean' else HOME/'evidence')/key

def grade(dest):
    t={r['id']:r for r in truth()}
    records=[]
    metrics=[]
    old=x.E
    try:
        for policy,where in [('standard',old),('guarded',HOME/'evidence')]:
            rows=unique(where/'omit/assignments.tsv')
            require(digest(where/'omit/assignments.tsv')==de.load(where/'omit/run.json')['output'],'Changed controls')
            x.E=old if policy=='standard' else ModelPaths()
            pred={i:rows[i] for i in t}
            for m in x.summarize(x.scores('omit',pred)):
                records.append(dict(policy=policy,**m))
            for cohort,flag in [('missing',True),('present',False)]:
                for rank in ['class','order','phylum']:
                    key=[k for k,r in t.items() if (r['class'] in PLAN['exclude_class'])==flag and r[rank]]
                    assigned=[k for k in key if pred[k][rank]]
                    correct=sum(t[k][rank]==pred[k][rank] for k in assigned)
                    metrics.append(dict(policy=policy,classes=cohort,rank=rank,labeled=len(key),
                        correct=correct,wrong=len(assigned)-correct,abstain=len(key)-len(assigned)))
    finally:x.E=old
    write(dest/'missing_classes.tsv',metrics)
    write(dest/'known_changes.tsv',records)

if __name__=='__main__':grade(Path(sys.argv[1]))
