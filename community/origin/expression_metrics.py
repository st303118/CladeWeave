"""Audit the differential-expression benchmark against origin and planted changes."""
from inputs_public import *
from envrna import write_tsv
from search import staging
from collections import defaultdict
from statistics import median
from math import isfinite
import json

def table(p):
    rows=list(read(p))
    out={r['id']:r for r in rows}
    require(len(rows)==len(out)>0,'Empty or duplicated matrix')
    return out

def evaluate(sim,red,fit,classification,out):
    record=json.loads((classification/'validation.json').read_text())
    for k,h in record['outputs'].items():require(digest(classification/k)==h,'Classification input')
    predictions={x['id']:x for x in read(classification/'predictions.tsv') if x['sample']=='expression'}
    truth=table(sim/'effects.tsv')
    reds=table(red/'red_effects.tsv')
    require(len(predictions)==1200 and len(truth)==len(reds)==1320 and set(reds)==set(truth),'Template accounting')
    require(all(truth[i]['taxid']==reds[i]['taxid'] for i in truth),'Origin change')
    require(all(truth[i]['taxid']==p['taxid'] for i,p in predictions.items()),'Truth mapping')
    known={'red':{i for i,v in truth.items() if v['taxid'] in ('2572395','3028027')},
           'diatom':{i for i,v in truth.items() if v['taxid']=='2843'}}
    called={'red':{i for i,v in predictions.items() if v['primary']=='Rhodophyta'},
            'diatom':{i for i,v in predictions.items() if v['species_taxid']=='2843'}}
    require(all(predictions[i]['channel']!='recovery_only' for g in called for i in called[g]),'Leak from recovery')
    maps=[*read(sim/'mapping.tsv'),*read(red/'red_mapping.tsv')]
    require(len(maps)==len({(r['panel'],r['library']) for r in maps})==168,'Replicate count')
    for arm,d,counts in [('complete',sim,'truth_counts'),('initial',sim,'truth_counts'),('red',red,'red_counts')]:
        libs=[r for r in maps if r['panel']==arm]
        require(len(libs)==(24 if arm=='red' else 72),'Library accounting')
        counts=table(d/(counts+'.tsv'))
        quant=table(d/(arm+'.NumReads.tsv'))
        require(set(quant)==(set(predictions) if arm=='initial' else set(truth)) and set(counts)==set(truth),'Quantified IDs')
        for r in libs:
            name=r['library']
            require(sum(int(v[name]) for v in counts.values())==int(r['simulated']) and
                    abs(sum(float(v[name]) for v in quant.values())-float(r['estimated']))<.05 and
                    abs(float(r['estimated'])-int(r['mapped']))<2,'Recount mismatch')
    alloc=defaultdict(list)
    for r in read(fit/'allocation.tsv'):
        arm='red' if r['library'].startswith('r') else r['panel']
        alloc[arm].append(float(r['rho']))
    require(sum(map(len,alloc.values()))==168,'Allocation rows')
    tasks=list(read(fit/'tasks.tsv'))
    keys={(r['group'],r['panel'],r['mask'],r['trial']):int(r['n']) for r in tasks}
    require(len(keys)==len(tasks)==32,'Benchmark model count')
    allfits=defaultdict(dict)
    for r in read(fit/'tests.tsv'):
        g,arm,mask,i,cond=[r[k] for k in ('group','panel','mask','trial','condition')]
        k=(g,arm,mask,i)
        name=r['id']
        require(k in keys and cond in ('shift','response') and name not in allfits[k,cond],'Unexpected estimate')
        require(name in (known[g] if mask=='known' else called[g]),'Wrong inclusion')
        require((r['correct_origin']=='TRUE')==(name in known[g]),'Source error')
        value=0 if cond=='shift' else int((truth if g=='diatom' else reds)[name]['effect'+i])
        require(float(r['truth'])==value and isfinite(float(r['log2FC'])),'Effect mismatch')
        allfits[k,cond][name]=r
    metrics=[]
    for k,n in sorted(keys.items()):
        g,arm,mask,i=k
        expected=known[g] if mask=='known' else called[g]
        require(n==len(expected),'Wrong subset size')
        allowed=truth if g=='diatom' else reds
        for cond in ('response','shift'):
            rows=allfits[k,cond]
            require((n<20 and not rows) or n>=20 and 20<=len(rows)<=n,'Dropped model')
            planted={q for q in known[g] if cond=='response' and int(allowed[q]['effect'+i])}
            require(len(planted)==(0 if cond=='shift' else 72 if g=='diatom' else 48),'Planted effects')
            hits={q for q,v in rows.items() if v['padj']!='NA' and float(v['padj'])<.05}
            tp=hits&planted
            same=sum(float(rows[q]['log2FC'])*float(rows[q]['truth'])>0 for q in tp)
            metrics.append([g,arm,mask,cond,i,n,len(rows),len(planted),len(planted&set(rows)),len(hits),len(tp),len(hits-tp),same])
    grouped=defaultdict(list)
    for rec in metrics:grouped[tuple(rec[:4])].append(rec)
    pooled=[]
    def ratio(a,b):return round(a/b,6) if b else ''
    checks={}
    for k,items in grouped.items():
        require(len(items)==4,'Missing trial')
        n,tested,ntrue,nkept,nsig,ntp,fp,direction=[sum(s[i] for s in items) for i in range(5,13)]
        false_trials=sum(s[11]>0 for s in items)
        recurring=set.intersection(*(set(q for q,r in allfits[(*k[:3],str(j)),k[3]].items()
                                  if r['padj']!='NA' and float(r['padj'])<.05 and int(r['truth'])==0) for j in range(1,5)))
        pooled.append([*k,n//4,tested,ntrue,nkept,nsig,ntp,fp,ratio(fp,nsig),ratio(ntp,ntrue),ratio(ntp,nkept),ratio(direction,ntp),false_trials,len(recurring)])
        if k[2]=='classified':
            label='_'.join(k)
            checks[label]=bool(ntp and fp/nsig<=.05 and ntp/ntrue>=.80 and direction/ntp>=.95) if k[3]=='response' else bool(tested and not recurring)
    for arm,values in alloc.items():checks[arm+'_median_rho']=median(values)>=.95
    with staging(out) as d:
        write_tsv(d/'trials.tsv','group panel mask condition trial set_size tested planted retained calls correct false right_direction'.split(),metrics)
        write_tsv(d/'expression.tsv','group panel mask condition set_size total_tests planted tested_changes calls correct false FDP recall conditional_recall direction false_trials recurring_null_hits'.split(),pooled)
        write_tsv(d/'quantification.tsv','panel libraries fragments mapped fraction median_rho'.split(),(
            (a,len(v),sum(int(r['simulated']) for r in maps if r['panel']==a),sum(int(r['mapped']) for r in maps if r['panel']==a),
             ratio(sum(int(r['mapped']) for r in maps if r['panel']==a),sum(int(r['simulated']) for r in maps if r['panel']==a)),median(v)) for a,v in alloc.items()))
        receipt=dict(classification=record['checks'],expression=checks,automatic_host_de=all(checks.values()) and record['passed'],
                     data={k.name:digest(k) for k in sorted(d.iterdir())},model_table=digest(fit/'tests.tsv'),classifier=digest(classification/'validation.json'))
        (d/'decision.json').write_text(json.dumps(receipt,indent=2)+'\n')
        print(checks)
if __name__=='__main__':evaluate(*map(Path,sys.argv[1:]))
