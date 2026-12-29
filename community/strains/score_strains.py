"""Score species calls and count discoveries against truth after both fits."""
from data import *
from collections import Counter,defaultdict
import math,itertools,shutil
PLAN=json.loads((HERE8/'protocol.json').read_text())
BASE=['known','first','second','union','screened']

def masks(rows):
    keys=list(rows[0])
    return BASE+['checked_first','checked_multi'] if 'checked_multi' in keys else BASE

def save(dest,rows):
    require(rows and all(list(r)==list(rows[0]) for r in rows),'Inconsistent columns')
    write_tsv(dest,list(rows[0]),(r.values() for r in rows))

def ratio(n,d):
    return round(n/d,6) if d else 'NA'

def classification(folder,out):
    rows=list(read(folder/'predictions.tsv'))
    MASKS=masks(rows)
    ordinary=[r for r in rows if r['region']!='chimera']
    refs={r['species']:r for r in read(HERE8/'sources.tsv') if r['role']=='anchor'}
    represented=sorted({r['species'] for r in ordinary if r['role']=='represented'})
    absent={r['species'] for r in ordinary if r['role']=='absent'}
    require(len(rows)==4880 and len(ordinary)==4800 and len(set(r['id'] for r in rows))==4880,'Templates')
    require(len(represented)==len(absent)==10 and absent.isdisjoint(refs) and set(represented)<=refs.keys(),'Source roles')
    records=[]
    for role in ['all','represented','absent']:
        for region in ['all','intact','partial']:
            subset=[r for r in ordinary if role in ('all',r['role']) and region in ('all',r['region'])]
            for field in ['expanded','coding','recovery_only' ]:
                def pred(r):
                    if field=='coding':return r['primary'] if r['channel']=='coding' else ''
                    return r[field] if r[field]!='unresolved' else ''
                target='lineage'
                hits=[r for r in subset if pred(r)]
                correct=sum(pred(r)==r[target] for r in hits)
                records.append(dict(role=role,region=region,field=field,n=len(subset),called=len(hits),correct=correct,
                                wrong=len(hits)-correct,precision=ratio(correct,len(hits)),recall=ratio(correct,len(subset))))
    save(out/'lineages.tsv',records)
    summary={}
    per=[]
    source=[]
    for field in MASKS[1:]:
        expected=represented
        panel=set(refs)
        require(all(not r[field] or r[field] in panel for r in rows),'Contradictory assignment')
        viable=True
        for k in sorted(panel):
            truth=[r for r in ordinary if r['species']==k]
            calls=[r for r in ordinary if r[field]==k]
            tp=sum(r['species']==k for r in calls)
            passed=not calls if not truth else tp>=len(truth)*PLAN['decision']['min_recall_each'] and tp>=len(calls)*PLAN['decision']['min_precision_each']
            viable=viable and passed
            per.append(dict(rule=field,species=k,name=refs[k]['organism'],n=len(truth),called=len(calls),correct=tp,
                            wrong=len(calls)-tp,precision=ratio(tp,len(calls)),recall=ratio(tp,len(truth)),passed=int(passed)))
        for k in sorted(absent|set(represented)):
            subset=[r for r in ordinary if r['species']==k]
            c=Counter(r[field] or 'abstain' for r in subset)
            for dest,n in sorted(c.items()):
                source.append(dict(rule=field,species=k,present=int(k in panel),predicted=dest,transcripts=n))
        calls=[r for r in ordinary if r[field]]
        n=sum(r['species']==r[field] for r in calls)
        m=sum(r['species'] in absent for r in calls)
        ch=sum(bool(r[field]) and r['region']=='chimera' for r in rows)
        summary[field]=dict(correct=n,wrong=len(calls)-n,absent_calls=m,chimera_calls=ch,
            present_queries=240*len(expected),precision=ratio(n,len(calls)),recall=ratio(n,240*len(expected)),
            pass_all=bool(viable and m==0 and ch==0))
    save(out/'by_species.tsv',per)
    save(out/'confusion.tsv',source)
    save(out/'species.tsv',[dict(rule=k,**s) for k,s in summary.items()])
    baseline,tested=('checked_first','checked_multi') if 'checked_multi' in MASKS else ('first','screened')
    first=summary[baseline]
    new=summary[tested]
    retained=sum(bool(r[baseline]) and r[baseline]==r['species']==r[tested] for r in ordinary)
    added=sum(bool(r[tested]) and r[tested]!=r[baseline] and r[tested]==r['species'] for r in ordinary)
    errors=sum(bool(r[tested]) and r[tested]!=r['species'] and r[tested]!=r[baseline] for r in ordinary)
    change=dict(correct_retained=retained,correct_gained=added,correct_lost=first['correct']-retained,new_errors=errors)
    change['improved']=bool(new['correct']>first['correct'] and new['wrong']*first['correct']<=first['wrong']*new['correct']
                            and not new['absent_calls'] and not new['chimera_calls'] and retained==first['correct'] and not errors)
    evidence=[]
    for tag in sorted(set(r['status'] for r in ordinary)):
        part=[r for r in ordinary if r['status']==tag]
        evidence.append(dict(status=tag,queries=len(part),called=sum(bool(r['screened']) for r in part),
                             correct=sum(r['screened']==r['species'] for r in part),
                             correct_new=sum(r['screened']==r['species'] and r['first']!=r['screened'] for r in part)))
    save(out/'reasons.tsv',evidence)
    return dict(change=change,default=records[:3],species=summary,chimera_lineage_calls=sum(r['region']=='chimera' and r['expanded']!='unresolved' for r in rows))

def bh(rows):
    finite=sorted((float(r['p']),i) for i,r in enumerate(rows) if r['p']!='NA')
    limit=1.
    for j in range(len(finite),0,-1):
        p,i=finite[j-1]
        require(0<=p<=1,'P value')
        limit=min(limit,p*len(finite)/j)
        require(math.isclose(limit,float(rows[i]['adj']),rel_tol=1e-10,abs_tol=1e-15),'BH mismatch')
    require(all((r['adj']=='NA')==(r['p']=='NA') for r in rows),'Missing values')
    return len(finite)

def expression(comp,sim,fit,out):
    truth={r['id']:r for r in read(comp/'predictions.tsv') if r['region']!='chimera'}
    labels={r['id']:r for r in read(comp/'labels.tsv')}
    MASKS=masks(list(labels.values()))
    require(set(truth)==set(labels) and len(labels)==4800,'Membership universe')
    effect={(r['id'],r['trial']):r for r in read(sim/'effects.tsv')}
    copies=Counter()
    groups=defaultdict(set)
    for k,r in truth.items():
        require(labels[k]['known']==(r['species'] if r['role']=='represented' else ''),'Oracle changed')
        for m in MASKS:
            t=labels[k][m]
            if m!='known':require(t==r[m] and (not t or r['channel']=='primary'),'Assignment leak')
            if t:groups[m,t].add(k)
        for j in '123':
            e=effect[k,j]
            if r['role']=='absent':
                require(math.isclose(float(e['shift']),math.log2(2.5)) and e['response']==e['shift'],'Absent effect')
            else:
                require(float(e['shift'])==0 and float(e['response']) in (-2,-1,0,1,2),'Truth')
                copies[j,r['species'],int(float(e['response']))]+=1
    require(len(effect)==14400 and len(copies)==150 and all(v==(192 if k[2]==0 else 12) for k,v in copies.items()),'Signal balance')
    obs={}
    totals=Counter()
    for r in read(sim/'NumReads.tsv'):
        obs[r['id']]=[round(float(r['s'+str(i)])) for i in range(1,55)]
    for r in read(sim/'planted.tsv'):
        for i in range(1,55):totals['s'+str(i)]+=int(r['s'+str(i)])
    mapping=list(read(sim/'mapping.tsv'))
    require(set(obs)==set(labels) and len(mapping)==len(totals)==54 and all(totals[r['library']]==int(r['simulated']) and abs(float(r['estimated'])-int(r['mapped']))<5 for r in mapping),'Counts')
    tests=defaultdict(list)
    for r in read(fit/'tests.tsv'):
        tests[r['mask'],r['species'],r['trial'],r['contrast'],r['method']].append(r)
    observed=set()
    scores=[]
    for row in read(fit/'groups.tsv'):
        mask,sp,trial=[row[x] for x in ('mask','species','trial')]
        members=groups[mask,sp]
        key=mask,sp,trial
        require(key not in observed and len(members)==int(row['selected']),'Group mismatch')
        observed.add(key)
        start=(int(trial)-1)*18
        use={k for k in members if sum(x>=10 for x in obs[k][start:start+18])>=6}
        require(len(use)==int(row['eligible']),'Eligibility')
        run=len(use)>=PLAN['decision']['min_features_for_fit']
        available=bool(groups['known',sp])
        for contrast,method in itertools.product(['shift','response'],['Wald','QL']):
            block=tests.pop((*key,contrast,method),[])
            require({r['id'] for r in block}==(use if run else set()) and len(block)==(len(use) if run else 0),'Missing fit')
            finite=bh(block)
            testable=sum(r['p']!='NA' and truth[r['id']]['species']==sp and float(effect[r['id'],trial][contrast])!=0 for r in block)
            calls=[r for r in block if r['adj']!='NA' and float(r['adj'])<PLAN['decision']['bh']]
            foreign=null=opposite=right=0
            for r in calls:
                k=r['id']
                lfc=float(effect[k,trial][contrast])
                if truth[k]['species']!=sp:foreign+=1
                elif not lfc:null+=1
                elif lfc*float(r['lfc'])<0:opposite+=1
                else:
                    require(lfc*float(r['lfc'])>0,'Zero effect')
                    right+=1
            scores.append(dict(mask=mask,species=sp,trial=trial,contrast=contrast,method=method,available=int(available),
                            selected=len(members),eligible=len(use),fit=int(run),finite=finite,
                            planted=48*int(available and contrast=='response'),testable_changes=testable,calls=len(calls),correct=right,
                            wrong_species=foreign,unchanged=null,opposite_direction=opposite))
    require(not tests and observed=={(m,sp,j) for m in MASKS for sp in (set(l[m] for l in labels.values())|set(l['known'] for l in labels.values()))-{''} for j in '123'},'Group coverage')
    save(out/'by_fit.tsv',scores)
    totals=[]
    for m,c,v in itertools.product(MASKS,['shift','response'],['Wald','QL']):
        rows=[r for r in scores if (r['mask'],r['contrast'],r['method'])==(m,c,v)]
        d={f:sum(r[f] for r in rows) for f in ['available','fit','finite','planted','testable_changes','calls','correct','wrong_species','unchanged','opposite_direction']}
        totals.append(dict(mask=m,contrast=c,method=v,**d,observed_error_fraction=ratio(d['calls']-d['correct'],d['calls']),
                       detected_among_testable=ratio(d['correct'],d['testable_changes']),end_to_end_detection=ratio(d['correct'],d['planted'])))
    save(out/'expression.tsv',totals)
    return dict(libraries=len(mapping),simulated=sum(int(r['simulated']) for r in mapping),mapped=sum(int(r['mapped']) for r in mapping),rows_checked=sum(r['finite'] for r in scores))

def run(comp,sim,fit,out):
    with staging(out) as d:
        results=classification(comp,d)
        results['de']=expression(comp,sim,fit,d)
        results['automatic_species_de']=False
        results['protocol']=digest(HERE8/'protocol.json')
        results['tables']={p.name:digest(p) for p in d.iterdir()}
        (d/'score.json').write_text(json.dumps(results,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
