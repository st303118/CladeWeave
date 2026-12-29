"""Recount taxonomic precision, hypotheses and known expression changes from primary records."""
from compare import *
import math,itertools
from collections import Counter,defaultdict

ARMS=('null','response','turnover','scale')
METHODS=('Wald','QL')
MODES=('exploratory','focal','known')

def write(path,rows):
    require(rows and all(r.keys()==rows[0].keys() for r in rows),'No records or inconsistent columns')
    write_tsv(path,list(rows[0]),[list(r.values()) for r in rows])

def unique(path):
    rows=list(read(path))
    d={r['id']:r for r in rows}
    require(len(d)==len(rows),'Repeated transcript')
    return d

def ratio(n,d):return round(n/d,6) if d else 'NA'

def taxonomy(folder,out):
    truth=unique(folder/'truth.tsv')
    pred=unique(folder/'assignments.tsv')
    require(len(truth)==5760 and list(truth)==list(pred),'Label order')
    require(len({r['locus'] for r in truth.values()})==len({r['protein'] for r in truth.values()})==5760,'Repeated loci')
    exact=set(de.load(folder/'source.audit.json')['exact_nt'])
    require(exact<=set(truth),'Exact matches')
    modes=de.load(folder/'modes.json')
    for arm in ['base','broad']:
        m=[modes[arm+'_'+t] for t in ['stramenopiles','green_plants','exploratory']]
        require(m[0]==m[1]==m[2] and m[0]['checked']==5760,'Mode disagreement')
    source={x['assembly']:x for x in sources()}
    counts=Counter()
    for k,r in pred.items():
        a=truth[k]
        e=source[a['assembly']]
        require(e['role']=='query' and all(e[t]==a[t] for t in ['taxid',*PLAN['ranks']]),'Origin')
        counts[a['trial'],a['assembly'],a['region']]+=1
        require((r['channel']=='recovery_only')==bool(r['recovery_only']),'Recovery flag')
        require(r['channel']=='primary' or not any(r[t] for t in de.RANKS),'Secondary label in analysis')
    require(len(counts)==96 and all(n==(80 if k[2]=='intact' else 40) for k,n in counts.items()),'Source balance')
    scores=[]
    errors=[]
    for rank in PLAN['ranks']:
        refs={r[rank] for r in source.values() if r['role']!='query'}
        for k,r in pred.items():
            if r[rank] and r[rank]!=truth[k][rank]:
                errors.append(dict(id=k,rank=rank,organism=source[truth[k]['assembly']]['organism'],truth=truth[k][rank],
                                   assigned=r[rank],represented=int(truth[k][rank] in refs),reason=r[rank+'_reason']))
        parts={'all':truth,'nonidentical':[k for k in truth if k not in exact]}
        for field in ['trial','region',rank]:
            for value in sorted({r[field] for r in truth.values()}):
                parts[field+'_'+value]=[k for k,r in truth.items() if r[field]==value]
        for tag,keys in parts.items():
            n=len(keys)
            yes=sum(bool(pred[k][rank]) for k in keys)
            tp=sum(pred[k][rank]==truth[k][rank] for k in keys)
            miss=sum(truth[k][rank] not in refs for k in keys)
            fp=sum(truth[k][rank] not in refs and bool(pred[k][rank]) for k in keys)
            scores.append(dict(rank=rank,subset=tag,queries=n,assigned=yes,correct=tp,wrong=yes-tp,precision=ratio(tp,yes),
                               recall=ratio(tp,n),missing_queries=miss,wrong_from_missing=fp))
    write(out/'classification.tsv',scores)
    if errors:write(out/'errors.tsv',errors)
    return truth,pred

def valid_p(rows,col):
    # Independent implementation of step-up adjustment using descending P values.
    order=sorted((float(r['p']),i) for i,r in enumerate(rows) if r['p']!='NA')
    end=1.
    for i in range(len(order)-1,-1,-1):
        p,j=order[i]
        end=min(end,p*len(order)/(i+1))
        require(0<=p<=1 and math.isclose(float(rows[j][col]),end,abs_tol=1e-14,rel_tol=1e-10),'Adjustment mismatch')
    require(all((r[col]=='NA')==(r['p']=='NA') for r in rows),'Invalid missing test')

def check_counts(d,seq):
    effect=unique(d/'effects.tsv')
    counts=unique(d/'NumReads.tsv')
    true=unique(d/'planted.tsv')
    eff=unique(d/'EffectiveLength.tsv')
    require(all(set(x)==set(seq) for x in (counts,true,eff,effect)),'Matrices differ')
    samples=list(read(d/'samples.tsv'))
    require([r['condition'] for r in samples]==[k for k in ('baseline',*ARMS) for _ in range(6)],'Trial design')
    keys=[r['sample'] for r in samples]
    mapping=list(read(d/'mapping.tsv'))
    require(len(set(keys))==30 and [r['library'] for r in mapping]==keys,'Library order')
    for item in mapping:
        k=item['library']
        n=sum(int(r[k]) for r in true.values())
        m=sum(float(r[k]) for r in counts.values())
        require(n==int(item['simulated']) and abs(m-int(item['mapped']))<5 and abs(m-float(item['estimated']))<.01,'Read counts')
    eligible=set()
    pos=set()
    sizes=Counter()
    turnover=defaultdict(dict)
    for k,r in seq.items():
        e=effect[k]
        x=float(e['response'])
        sizes[r['assembly'],x]+=1
        v=float(e['turnover'])
        require((v==0 or math.isclose(v,math.log2(2.5))) and int(e['scale'])==int(r['class'] in ('3166','33836')),'Shift')
        require(turnover[r['genus']].setdefault(r['assembly'],v)==v,'Non-uniform turnover')
        a=[round(float(counts[k][j])) for j in keys]
        require(min(a)>=0 and all(math.isfinite(float(eff[k][j])) and float(eff[k][j])>0 for j in keys),'Bad estimate')
        if sum(v>=10 for v in a)>=6:eligible.add(k)
        if min(a)>0:pos.add(k)
    require(len(sizes)==120 and all(n==(96 if v==0 else 6) and v in (-2,-1,0,1,2) for (_,v),n in sizes.items()),'Effect balance')
    require(all(sum(bool(v) for v in g.values())==int(len(g)>1) for g in turnover.values()),'Turnover pattern')
    return effect,eligible,pos

def recount(folder,out):
    truth,pred=taxonomy(folder,out)
    comparisons=[]
    pergroup=[]
    for j in '12':
        seq={k:r for k,r in truth.items() if r['trial']==j}
        effect,eligible,pos=check_counts(folder/'sim'/j,seq)
        for rank in PLAN['ranks']:
            focus=PLAN['focal'][rank]
            reference={}
            for mode in MODES:
                d=folder/'models'/(j+'_'+rank+'_'+mode)
                groups=defaultdict(set)
                for k in seq:
                    g=(truth if mode=='known' else pred)[k][rank]
                    if g and (mode!='focal' or g==focus):groups[g].add(k)
                info={r['group']:r for r in read(d/'groups.tsv')}
                require(set(info)==set(groups),'Missing group')
                expect={}
                for g,ids in groups.items():
                    use=ids & eligible
                    reason='few_eligible' if len(use)<20 else 'few_normalizers' if len(use&pos)<10 else 'ok'
                    x=info[g]
                    require(int(x['selected'])==len(ids) and int(x['eligible'])==len(use) and
                            int(x['fitted'])==int(reason=='ok') and x['reason']==reason,'Count filter')
                    if reason=='ok':expect.update({k:g for k in use})
                blocks=defaultdict(list)
                for r in read(d/'de.tsv'):
                    require(r['rank']==rank and r['baseline']=='baseline' and expect.get(r['id'])==r['taxid'],'Mismatch in fit')
                    blocks[r['method'],r['contrast']].append(r)
                require(set(blocks)==set(itertools.product(METHODS,ARMS)),'Incomplete tests')
                universe=[k for k in seq if mode!='focal' or truth[k][rank]==focus]
                require(mode!='focal' or any(v==focus for v in expect.values()),'Focal group skipped')
                for (method,arm),rows in sorted(blocks.items()):
                    require(len(rows)==len(expect) and {r['id'] for r in rows}==set(expect),'Model universe')
                    valid_p(rows,'report_bh')
                    by=defaultdict(list)
                    for r in rows:
                        by[r['taxid']].append(r)
                        if r['taxid']==focus and mode!='known':
                            key=(method,arm,r['id'])
                            for c in ['log2FoldChange','p','within_group_bh']:
                                if mode=='exploratory':reference[key,c]=r[c]
                                else:
                                    v=reference[key,c]
                                    require(r[c]==v or math.isclose(float(r[c]),float(v),rel_tol=1e-8,abs_tol=1e-12),'Focal refit mismatch')
                        require(int(r['significant'])==int(r['report_bh']!='NA' and float(r['report_bh'])<.05),'Decision')
                    for g,part in by.items():valid_p(part,'within_group_bh')
                    for g in ['all',*sorted(groups)]:
                        part=rows if g=='all' else by[g]
                        scope=universe if g=='all' else [k for k in universe if truth[k][rank]==g]
                        n=sum(float(effect[k]['response'])!=0 for k in scope) if arm=='response' else 0
                        testable=correct=incorrect=wrong_sign=unchanged=shifted=0
                        valid=[r for r in part if r['p']!='NA']
                        calls=sum(int(r['significant']) for r in valid)
                        for r in valid:
                            k=r['id']
                            signal=float(effect[k]['response']) if arm=='response' else 0.
                            right=r['taxid']==truth[k][rank]
                            testable+=int(right and signal!=0)
                            if not int(r['significant']):continue
                            if arm=='turnover':shifted+=int(float(effect[k]['turnover'])>0)
                            if not right:incorrect+=1
                            elif not signal:unchanged+=1
                            elif float(r['log2FoldChange'])*signal<=0:wrong_sign+=1
                            else:correct+=1
                        fitted=sum(int(x['fitted']) for x in info.values()) if g=='all' else int(info[g]['fitted'])
                        item=dict(trial=j,rank=rank,mode=mode,taxid=g,method=method,contrast=arm,groups=len(groups) if g=='all' else 1,
                                  fitted=fitted,eligible=len(part),finite=len(valid),planted=n,testable=testable,calls=calls,correct=correct,
                                  wrong_taxon=incorrect,opposite=wrong_sign,unchanged_source=unchanged,turnover_source=shifted)
                        require(calls==correct+incorrect+wrong_sign+unchanged,'Incomplete decomposition')
                        (comparisons if g=='all' else pergroup).append(item)
    write(out/'by_trial.tsv',comparisons)
    write(out/'by_group.tsv',pergroup)
    totals=[]
    for rank,mode,method,arm in itertools.product(PLAN['ranks'],MODES,METHODS,ARMS):
        rows=[x for x in comparisons if (x['rank'],x['mode'],x['method'],x['contrast'])==(rank,mode,method,arm)]
        require(len(rows)==2,'Trial count')
        item=dict(rank=rank,mode=mode,method=method,contrast=arm)
        item.update({f:sum(x[f] for x in rows) for f in list(rows[0])[6:]})
        item['detection']=ratio(item['correct'],item['testable'])
        item['overall']=ratio(item['correct'],item['planted'])
        item['incorrect_fraction']=ratio(item['calls']-item['correct'],item['calls']) if arm=='response' else 'NA'
        totals.append(item)
    write(out/'expression.tsv',totals)

if __name__=='__main__':
    with staging(Path(sys.argv[2])) as dest:recount(Path(sys.argv[1]),dest)
