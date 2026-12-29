"""Summarize paired trials and verify identical family membership in the second fit."""
from check_stress import families
from inputs_public import *
from envrna import write_tsv
from search import staging
from statistics import mean
from followup import monte_carlo_se
from collections import defaultdict

def summarize(out,stress,dest):
    w=families(stress/'stress_tests.tsv',['panel','contrast'])
    q=families(out/'alternative.tsv',['panel','contrast'])
    require(w.keys()==q.keys() and len(w)==10,'Families')
    tab=[]
    for k,r in w.items():
        require(r.keys()==q[k].keys(),'Unequal feature sets')
        require(all(x['taxid']==q[k][i]['taxid'] and x['red_effect']==q[k][i]['red_effect'] for i,x in r.items()),'Truth changed')
        for method,entries in [('Wald',r),('QL',q[k])]:
            sig=[x for x in entries.values() if float(x['padj'])<.05]
            hits=sum(float(x['red_effect'])!=0 for x in sig)
            congener=sum(x['taxid']=='267567' for x in sig)
            tab.append([*k,method,len(entries),len(sig),hits,congener,len(sig)-hits-congener])
    trial=defaultdict(dict)
    for r in read(out/'paired.tsv'):
        key=(r['group'],r['test'],r['method'])
        n=int(r['trial'])
        require(n not in trial[key] and int(r['called'])==int(r['false'])+int(r['correct']) and
                abs(float(r['fdp'])-int(r['false'])/max(1,int(r['called'])))<1e-12,'Trial mismatch')
        trial[key][n]=r
    require(len(trial)==8,'Pairing')
    totals=[]
    for (g,t,m),reps in sorted(trial.items()):
        require(set(reps)==set(range(1,101)),'Missing trials')
        require(all(v['retained']==trial[g,t,'Wald'][i]['retained'] and v['planted']==trial[g,t,'Wald'][i]['planted'] for i,v in reps.items()),'Mask disagreement')
        vals=[float(v['fdp']) for v in reps.values()]
        total=lambda f:sum(int(v[f]) for v in reps.values())
        proportion=lambda f:total('correct')/total(f) if total(f) else ''
        totals.append([g,t,m,len(vals),sum(v>0 for v in vals),mean(vals),monte_carlo_se(vals),total('called'),
                      total('false'),total('wrong_sign'),proportion('planted'),proportion('retained')])
    with staging(dest) as d:
        write_tsv(d/'model_stress.tsv','set contrast method features calls true_red wrong_species unchanged'.split(),tab)
        write_tsv(d/'model_check.tsv','group test method trials trials_with_false_calls mean_FDP Monte_Carlo_SE calls false wrong_sign recall conditional_recall'.split(),totals)

if __name__=='__main__':summarize(*map(Path,sys.argv[1:]))
