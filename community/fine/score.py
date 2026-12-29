"""Recalculate rank calls, losses, DE agreement, estimated mass and simulation outcomes offline."""
from panel import *
import fine_rank,model_review as mr
from score_trials import summarize,HEADER
from envrna import write_tsv
from statistics import median
from itertools import chain
import math

E=HERE/'evidence'
I=E/'input'
PREV=HERE.parent/'coverage/evidence'
SPEC=de.load(HERE/'protocol.json')
def save(out,name,rows):
    values=list(rows)
    require(values and all(list(r)==list(values[0]) for r in values),'Inconsistent fields')
    write_tsv(out/(name+'.tsv'),list(values[0]),(r.values() for r in values))
def index(path,key='id'):
    a=list(de.table(path))
    b={r[key]:r for r in a}
    require(len(b)==len(a),'Duplicate rows')
    return b
def get_panel(arm):
    d=I/arm
    truth=index(I/'labels.tsv')
    ancestors=index(d/'ancestors.tsv','taxid')
    class Lookup:
        def ancestor(self,t,k):return int(ancestors[str(t)][k]) if ancestors[str(t)][k] else None
        def label(self,t):return ancestors[str(t)]['lineage']
    tree=Lookup()
    old,new,features,decisions=[index(d/(n+'.tsv')) for n in ['standard','fine','features','decisions']]
    require(all(list(x)==list(truth) for x in [old,new,features,decisions]),'Incomplete join')
    shards=de.load(d/'shards.json')
    counter=collections.Counter()
    require(len(shards)==4,'Shard count')
    cert=de.load(d/'nested.json')
    require(not cert['exact_dna'] and len(cert['queries'])==4,'DNA overlap')
    for j,s in enumerate(shards):
        r=s['policy']
        require(r['source']==digest(S/'fine_rank.py') and r['extension']==digest(d/'nested.json')
            and r['fasta']==cert['queries'][j] and s['old']['channels']==r['channels'],'Changed source or certificate')
        counter.update(r['channels'])
        for a in ['base','near','far']:
            m=s['modes']
            require(m[a+'_exploratory']==m[a+'_green_plants']==m[a+'_stramenopiles'] and
                    m[a+'_exploratory']['checked']==r['queries'],'Mode disagreement')
    require(counter==collections.Counter(r['channel'] for r in new.values()),'Channel totals')
    for k,r in old.items():
        result,dropped,why=fine_rank.call(r,features[k],tree)
        require(result==new[k] and decisions[k]['basis']==why and
                decisions[k]['superseded_taxids']==';'.join(map(str,dropped)),'Changed rank decision')
        if r['channel']!='primary':require(result==r and not any(result[z] for z in de.RANKS),'Channel leakage')
    return truth,old,new,features

def ranks(out):
    scores=[]
    changes=[]
    channels=[]
    for arm in SPEC['panels']:
        truth,old,new,features=get_panel(arm)
        bins=collections.defaultdict(list)
        for i,r in truth.items():
            bins[r['source']].append(i)
            if r['source']=='control':bins[r['taxid']].append(i)
        for src,ids in sorted(bins.items()):
            n=len(ids)
            ch=collections.Counter(new[i]['channel'] for i in ids)
            channels.append(dict(panel=arm,source=src,n=n,primary=ch['primary'],coding=ch['coding'],recovery_only=ch['recovery_only'],
                    unresolved=ch['unresolved'],no_reported_competitor=sum(not (features[i]['new_aa'] or features[i]['new_nt']) for i in ids)))
            for rank in de.RANKS:
                valid=[i for i in ids if truth[i][rank]]
                hits=[]
                for policy,rows in [('standard',old),('fine',new)]:
                    matched={i for i in valid if rows[i][rank]==truth[i][rank]}
                    wrong={i for i in valid if rows[i][rank] and i not in matched}
                    hits.append((matched,wrong))
                    scores.append(dict(panel=arm,source=src,rank=rank,policy=policy,n=n,known=len(valid),matched=len(matched),
                        discordant=len(wrong),abstained=len(valid)-len(matched)-len(wrong),unknown_truth=n-len(valid),
                        fraction_matched=round(len(matched)/len(valid),6) if valid else 'NA',
                        agreement_when_assigned=round(len(matched)/len(matched|wrong),6) if matched|wrong else 'NA'))
                (a,b),(c,f)=hits
                changes.append(dict(panel=arm,source=src,rank=rank,added_match=len(c-a),lost_match=len(a-c),
                    added_discordance=len(f-b),removed_discordance=len(b-f),net_matches=len(c)-len(a),net_discordance=len(f)-len(b)))
    save(out,'ranks',scores)
    save(out,'changes',changes)
    save(out,'channels',channels)

def diagnostics():
    for p in sorted((E/'coral').glob('*.tsv')):
        a,r,t=p.stem.split('_')
        other=a+'_'+r+('_exploratory' if a=='source' else '_focal')
        yield 'coral',a,r,t,PREV/'study'/other/'de.tsv',p,PREV/'input/counts.tsv'
    for study in SPEC['groups']:
        for p in sorted((E/study/'diagnostics').glob('*.tsv')):
            a,r,t=p.stem.rsplit('_',2)
            other=a+'_'+r+('_focal' if a=='source' else '_exploratory')
            yield study,a,r,t,E/study/other/'de.tsv',p,I/study/'counts.tsv'

def sequential_sum(values):
    """Match the original cohort table's left-to-right additions on Python 3.12+."""
    total = 0.0
    for value in values:
        total += value
    return total


def check_de(out):
    scores=[]
    shares=[]
    overlap=[]
    for study,targets in SPEC['groups'].items():
        design=list(read(I/study/'samples.tsv'))
        names=[s['sample'] for s in design]
        counts=index(I/study/'counts.tsv')
        smallest=min(collections.Counter(s['condition'] for s in design).values())
        require(all(sum(round(float(x[k]))>=10 for k in names)>=smallest for x in counts.values()),'Unexpected low count row')
        source=list(read(E/study/'source_family_focal/de.tsv'))
        for key,rank,mode in de.load(E/study/'manifest.json')['jobs']:
            t=targets[rank]
            if key=='source':
                g={k:t for k in counts}
            else:
                arm,policy=key.split('_')
                g={r['id']:r[rank] for r in read(I/arm/(policy+'.tsv')) if r['id'] in counts}
                require(list(g)==list(counts),'Wrong cohort order')
            if mode=='focal' and key!='source' and rank=='family':
                for row in design:
                    sample=row['sample']
                    mass=sequential_sum(float(v[sample]) for v in counts.values())
                    selected=sequential_sum(float(counts[i][sample]) for i,j in g.items() if j==t)
                    shares.append(dict(study=study,policy=key,sample=sample,condition=row['condition'],selected=selected,
                                       cohort=mass,cohort_fraction=round(selected/mass,8)))
            folder=E/study/(key+'_'+rank+('_focal' if key=='source' else '_exploratory'))
            groups=index(folder/'groups.tsv','group')
            bins=collections.Counter(v for v in g.values() if v)
            require(groups.keys()==bins.keys(),'Missing group')
            fitted=set()
            for b,r in groups.items():
                s=sum(all(round(float(counts[k][c]))>0 for c in names) for k in g if g[k]==b)
                reason='few_eligible' if bins[b]<20 else 'few_normalizers' if s<10 else 'ok'
                require(int(r['selected'])==int(r['eligible'])==bins[b] and r['reason']==reason and int(r['fitted'])==int(reason=='ok'),'Group eligibility')
                if reason=='ok':fitted.add(b)
            all_rows=list(read(folder/'de.tsv'))
            report=[]
            for m in ['Wald','QL']:
                rows=[r for r in all_rows if r['method']==m]
                require(len(rows)==len({r['id'] for r in rows}) and {r['id'] for r in rows}=={i for i,b in g.items() if b in fitted},'Row membership')
                for r,q in zip(rows,de.adjust([dict(p=r['p'],lfc=r['log2FoldChange']) for r in rows])):
                    require(g[r['id']]==r['taxid'] and r['rank']==rank and r['baseline']==design[0]['condition'] and r['contrast']==design[-1]['condition']
                        and mr.close(r['report_bh'],q) and int(r['significant'])==int(q!='NA' and q<.05),'Changed BH or direction')
                for tax in fitted:
                    sub=[r for r in rows if r['taxid']==tax]
                    for r,q in zip(sub,de.adjust([dict(p=r['p'],lfc=r['log2FoldChange']) for r in sub])):
                        require(mr.close(r['within_group_bh'],q),'Changed within-group BH')
                focal=mode=='focal'
                scope=[r for r in rows if r['taxid']==t or not focal]
                def sig(r):
                    q=r['within_group_bh' if focal else 'report_bh']
                    return q!='NA' and float(q)<.05
                hits={r['id'] for r in scope if sig(r)}
                report.append(hits)
                target_hits={i for i in hits if g[i]==t}
                benchmark={r['id'] for r in source if r['method']==m and r['significant']=='1'}
                scores.append(dict(study=study,policy=key,rank=rank,mode='comparator' if key=='source' else mode,
                    method=m,selected=bins[t],target_status=groups.get(t,{}).get('reason','no_members'),
                    groups=int(t in fitted) if focal else len(fitted),tested=sum(r['p']!='NA' for r in scope),
                    calls=len(hits),target_calls=len(target_hits),shared_with_source=len(target_hits&benchmark)))
            overlap.append(dict(study=study,policy=key,rank=rank,mode='comparator' if key=='source' else mode,
                both=len(report[0]&report[1]),wald_only=len(report[0]-report[1]),ql_only=len(report[1]-report[0])))
    save(out,'fits',scores)
    save(out,'agreement',overlap)
    save(out,'cohort_shares',shares)
    summaries=[]
    differences=[]
    for study,arm,rank,t,path,refit,counts in diagnostics():
        s,h=mr.check_and_summarize(path,refit,t,counts)
        summaries.append(dict(study=study,policy=arm,rank=rank,**s))
        for row in h:differences.append([study,arm,rank,t,*row])
    save(out,'diagnostics',summaries)
    write_tsv(out/'candidates.tsv',['study','policy','rank','taxid',*mr.COLUMNS],differences)
def build(out):
    with staging(out) as dest:
        ranks(dest)
        check_de(dest)
        write_tsv(dest/'trials.tsv',HEADER,summarize(chain.from_iterable(read(E/(k+'.tsv')) for k in ['first','repeat'])))
if __name__=='__main__':build(Path(sys.argv[1]))
