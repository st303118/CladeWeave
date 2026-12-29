"""Independently check membership, test sets, multiplicity and signed detection."""
from bench import *
from evaluate_lineage import unique,check_counts,valid_p,write,ARMS,METHODS,MODES
from collections import Counter,defaultdict
import itertools,math

E=HERE/'evidence'

def scores(panel,pred):
    records=[]
    for j in '12':
        rows={r['id']:r for r in truth() if r['trial']==j}
        effects,eligible,pos=check_counts(BASE/'sim'/j,rows)
        for rank in PLAN['ranks']:
            focal=PLAN['focal'][rank]
            same={}
            for mode in MODES:
                source=rows if mode=='known' else pred
                groups=defaultdict(set)
                for k in rows:
                    g=source[k][rank]
                    if g and (mode!='focal' or g==focal):
                        require(mode=='known' or pred[k]['channel']=='primary','Nonprimary label')
                        groups[g].add(k)
                d=E/('ocean' if mode=='known' else panel)/'models'/(j+'_'+rank+'_'+mode)
                meta=list(read(d/'groups.tsv'))
                require(len(meta)==len(groups) and set(r['group'] for r in meta)==set(groups),'Group list')
                fitted={}
                for r in meta:
                    g=r['group']
                    ids=groups[g]
                    test=ids & eligible
                    reason='few_eligible' if len(test)<20 else 'few_normalizers' if len(test&pos)<10 else 'ok'
                    require((len(ids),len(test),int(reason=='ok'),reason)==
                            (int(r['selected']),int(r['eligible']),int(r['fitted']),r['reason']),'Filter mismatch')
                    if reason=='ok':fitted.update({i:g for i in test})
                tests=defaultdict(list)
                require(fitted and (mode!='focal' or set(fitted.values())=={focal}),'No valid fit')
                for r in read(d/'de.tsv'):
                    require(r['rank']==rank and r['baseline']=='baseline' and fitted.get(r['id'])==r['taxid'],'Fit mismatch')
                    tests[r['method'],r['contrast']].append(r)
                require(set(tests)==set(itertools.product(METHODS,ARMS)),'Contrast or method missing')
                for (method,arm),part in sorted(tests.items()):
                    require(len(part)==len(fitted) and set(r['id'] for r in part)==set(fitted),'Tested transcripts')
                    valid_p(part,'report_bh')
                    by=defaultdict(list)
                    for r in part:
                        by[r['taxid']].append(r)
                        require(int(r['significant'])==int(r['report_bh']!='NA' and float(r['report_bh'])<.05),'Significance')
                        if mode!='known' and r['taxid']==focal:
                            for col in ('p','log2FoldChange','within_group_bh'):
                                key=(method,arm,r['id'],col)
                                v=same.setdefault(key,r[col]) if mode=='exploratory' else same[key]
                                require(r[col]==v or math.isclose(float(r[col]),float(v),abs_tol=1e-12,rel_tol=1e-8),'Mode mismatch')
                    for block in by.values():valid_p(block,'within_group_bh')
                    for g,block in [('all',part),*sorted(by.items())]:
                        label=focal if mode=='focal' else g
                        ids=[i for i,a in rows.items() if a[rank] and (label=='all' or a[rank]==label)]
                        signals={i:float(effects[i]['response']) for i in ids if arm=='response' and float(effects[i]['response'])}
                        stats=Counter()
                        for r in block:
                            k=r['id']
                            if r['p']=='NA':continue
                            stats['tested']+=1
                            right=rows[k][rank]==r['taxid']
                            if right and k in signals:stats['testable']+=1
                            if r['significant']!='1':continue
                            stats['calls']+=1
                            if not rows[k][rank]:stats['unscored']+=1
                            elif not right:stats['wrong_taxon']+=1
                            elif arm!='response':stats['other_control']+=1
                            elif k not in signals:stats['unchanged']+=1
                            elif float(r['log2FoldChange'])*signals[k]<=0:stats['wrong_sign']+=1
                            else:stats['correct']+=1
                        fields=['tested','testable','calls','correct','wrong_taxon','unscored','unchanged','wrong_sign','other_control']
                        require(stats['calls']==sum(stats[x] for x in fields[3:]),'Unaccounted calls')
                        records.append(dict(panel=panel,trial=j,rank=rank,mode=mode,taxid=g,method=method,contrast=arm,
                            truth=len(ids),planted=len(signals),eligible=len(block),**{x:stats[x] for x in fields}))
    return records

def summarize(records):
    totals=[]
    for p in sorted({r['panel'] for r in records}):
        for rank,mode,method,arm in itertools.product(PLAN['ranks'],MODES,METHODS,ARMS):
            parts=[r for r in records if (r['panel'],r['rank'],r['mode'],r['taxid'],r['method'],r['contrast'])==(p,rank,mode,'all',method,arm)]
            require([r['trial'] for r in parts]==['1','2'],'Missing trial')
            total=dict(panel=p,rank=rank,mode=mode,method=method,contrast=arm)
            total.update({k:sum(r[k] for r in parts) for k in list(parts[0])[7:]})
            totals.append(total)
    return totals

if __name__=='__main__':
    for r in summarize(scores('ocean',unique(BASE/'assignments.tsv'))):
        if r['method']=='Wald':
            print(*(str(x) for x in r.values()))
