"""Recount broad lineage, rank and differential-expression performance after the searches."""
from study import *
import guard_profile,math,tempfile,itertools
from collections import defaultdict
from controls import unique,write,x
E=HERE/'evidence'
def assess(dest):
    truth={r['id']:r for r in labels(E)}
    modal=de.load(E/'shards.json')
    check=de.load(E/'cohort.json')
    require(len(truth)==check['queries']==sum(r['records'] for r in check['parts']),'Query count')
    panel=de.load(E/'panel.json')
    overlap=de.load(E/'overlap.json')
    require(overlap['panel']==digest(E/'panel.json') and overlap['sequences']==[p['sha256'] for p in check['parts']]
            and len(truth)==overlap['queries'] and not overlap['overlap']['fna'],'Exact whole-query overlap or unknown cohort')
    excluded=set(overlap['overlap']['faa'])
    require(all(truth[k]['source']=='holdout' for k in excluded),'Unknown overlapping gene')
    old=unique(E/'baseline.tsv')
    a=unique(E/'standard/assignments.tsv')
    b=unique(E/'guarded/assignments.tsv')
    require(truth.keys()==a.keys()==b.keys()==old.keys(),'Mixed cohort')
    for arm in ['standard','guarded']:
        list(de.labels(E/arm,'class','exploratory',None))
        m=de.load(E/arm/'run.json')
        require(m['queries']==len(a),'Missing query')
        data=E/'input'/arm
        require(m['output']==digest(E/arm/'assignments.tsv') and de.load(data/'run.json')['source']==digest(E/arm/'run.json'),'Mismatched assignments')
        study={k:r for k,r in (a if arm=='standard' else b).items() if truth[k]['source'] in ('host','alga')}
        require(unique(data/'assignments.tsv')==study,'Subsetting error')
    for part,r in zip_longest(check['parts'],modal):
        for arm in ['base','broad']:
            lineages=Counter()
            require(part['sha256']==r['search']['fasta'] and r['search']['queries']==part['records'],'Shard mismatch')
            for mode in ['exploratory','alveolates','stramenopiles']:
                z=r['modes'][arm+'_'+mode]
                require(z['checked']==part['records'] and z['run']==r['profile']['inputs'][arm]
                        and z['lineages']==r['modes'][arm+'_exploratory']['lineages'],'Mismatched mode')
    for arm,source in [('base',old),('broad',a)]:
        expected=Counter()
        for r in modal:expected.update(r['modes'][arm+'_exploratory']['lineages'])
        require(expected==Counter(row['lineage'] for row in source.values()),'Lineage summary')
    for k,r in a.items():
        z=b[k]
        require(all(not z[t] or z[t]==r[t] for t in de.RANKS) and r['recovery_only']==z['recovery_only']
            and (z['lineage']=='unresolved' or z['lineage']==r['lineage'])
            and (r['channel']=='primary' or z==r),'Improper promotion')
    with tempfile.TemporaryDirectory() as temp:
        work=Path(temp)
        for target in ('alveolates','stramenopiles'):
            joint=work/target
            guard_profile.profile(E/'guarded',joint,'both',target)
            for mode in ['exploratory','focal']:
                alone=work/(mode+target)
                guard_profile.profile(E/'guarded',alone,mode,target if mode=='focal' else None)
                for name in (mode+'.tsv','recovery_only.tsv'):
                    require(digest(alone/name)==digest(joint/name),'Guarded mode mismatch')
            require(unique(joint/'recovery_only.tsv')=={k:dict(id=k,recovery_only=r['recovery_only']) for k,r in a.items() if r['recovery_only']},'Recovery changed')
    groups=defaultdict(list)
    for k,t in truth.items():
        s=t['source']
        groups[s].append(k)
        if s=='holdout':
            if k not in excluded:groups['nonidentical_cds'].append(k)
            groups['holdout_'+t['taxid']].append(k)
            groups['genus_absent' if t['taxid'] in ('2562237','2562239') else 'congener_present'].append(k)
        if s=='tara' and t['class']=='2864':groups['tara_dino'].append(k)
        if s in ('alga','host'):groups['study'].append(k)
    metrics=[]
    channels=[]
    focal=[]
    for name,keys in groups.items():
        counts=Counter(a[k]['channel'] for k in keys)
        channels.append(dict(cohort=name,total=len(keys),primary=counts['primary'],guarded=sum(b[k]['channel']=='primary' for k in keys),
                            coding=counts['coding'],recovery_only=counts['recovery_only'],unresolved=counts['unresolved']))
        for arm,rows in [('base',old),('standard',a),('guarded',b)]:
            for rank in (['lineage'] if arm=='base' else ['lineage','class','order','phylum']):
                eligible=[k for k in keys if truth[k][rank] not in ('','unresolved')]
                calls=[k for k in eligible if rows[k][rank] not in ('','unresolved')]
                correct=sum(truth[k][rank]==rows[k][rank] for k in calls)
                metrics.append(dict(cohort=name,panel=arm,rank=rank,scorable=len(eligible),correct=correct,
                                    disagree=len(calls)-correct,abstain=len(eligible)-len(calls),unknown=len(keys)-len(eligible)))
            if name in ('study','tara','enriched'):
                target='alveolates' if name=='study' else 'stramenopiles'
                for rank,g in [('lineage',target)]+(list(FOCAL.items()) if name=='study' and arm!='base' else []):
                    positive={k for k in keys if truth[k][rank]==g}
                    predicted={k for k in keys if rows[k][rank]==g}
                    focal.append(dict(cohort=name,panel=arm,rank=rank,target=g,source=len(positive),assigned=len(predicted),
                            agreement=len(positive&predicted),other_bin=len(predicted-positive),miss=len(positive-predicted)))
    write(dest/'classification.tsv',metrics)
    write(dest/'channels.tsv',channels)
    write(dest/'focal.tsv',focal)

def expression(dest):
    data=E/'input'
    sources=unique(data/'sources.tsv')
    sample=list(read(data/'samples.tsv'))
    cohort=de.load(E/'cohort.json')
    require([r['condition'] for r in sample]==['48hr']*3+['72hr']*3,'Incorrect design')
    for n in ('counts.tsv','samples.tsv'):require(digest(data/n)==cohort['outputs'][n],'Changed matrix')
    names=[r['sample'] for r in sample]
    counts={r['id']:[round(float(r[n])) for n in names] for r in read(data/'counts.tsv')}
    require(list(counts)==list(sources) and all(sum(v>=10 for v in c)>=3 for c in counts.values()),'Eligibility')
    require(all(src=={k:r[k] for k in src} for r,src in zip(read(E/'labels.tsv'),sources.values())),'Source bin mismatch')
    summaries=[]
    agreement=[]
    for rank,target in FOCAL.items():
        controls={}
        for arm,mode in [('source','exploratory'),('standard','exploratory'),('standard','focal'),('guarded','exploratory'),('guarded','focal')]:
            src=arm=='source'
            groups=defaultdict(set)
            want=defaultdict(set)
            if src:
                assignments=[(k,'primary' if s[rank] else 'unresolved',s[rank]) for k,s in sources.items()]
            else:
                assignments=list(de.labels(data/arm,rank,mode,target if mode=='focal' else None))
            require([z[0] for z in assignments]==list(sources),'ID order')
            for k,ch,v in assignments:
                if v:
                    require(ch=='primary','Recovery in model')
                    groups[v].add(k)
                if sources[k][rank]:want[sources[k][rank]].add(k)
            d=E/'study'/'_'.join((arm,rank,mode))
            rec=de.load(d/'run.json')
            with tempfile.TemporaryDirectory() as temp:
                p=Path(temp)
                write_tsv(p/'labels.tsv',['id','channel','group'],assignments)
                write_tsv(p/'unit.tsv',['id',*names],([k]+[1]*6 for k in sources))
                require(rec['outputs']['labels.tsv']==digest(p/'labels.tsv') and rec['inputs']['lengths']==digest(p/'unit.tsv'),'Design integrity')
            inputs={'model':de.MODEL,'driver':HERE/'fit_study.py' if src else Path(de.__file__),'samples':data/'samples.tsv','counts':data/'counts.tsv'}
            if not src:inputs.update(assignments=data/arm/'assignments.tsv',rank_receipt=data/arm/'run.json')
            else:inputs['sources']=data/'sources.tsv'
            require(all(digest(path)==rec['inputs'][k] for k,path in inputs.items()),'Fit provenance')
            for name in ('groups.tsv','de.tsv','summary.tsv'):
                require(digest(d/name)==rec['outputs'][('fit/' if name=='groups.tsv' else '')+name],'Changed fit')
            details={r['group']:r for r in read(d/'groups.tsv')}
            require(details.keys()==groups.keys(),'Group mismatch')
            fitted={}
            for k,ix in groups.items():
                reason='few_eligible' if len(ix)<20 else 'few_normalizers' if sum(min(counts[i])>0 for i in ix)<10 else 'ok'
                v=details[k]
                require(v['reason']==reason and int(v['fitted'])==int(reason=='ok') and int(v['selected'])==int(v['eligible'])==len(ix),'Fit size')
                if reason=='ok':fitted.update({i:k for i in ix})
            by=defaultdict(dict)
            for r in read(d/'de.tsv'):
                k=r['id']
                require(k not in by[r['method']] and fitted[k]==r['taxid'] and r['contrast']=='72hr'
                        and r['baseline']=='48hr' and r['rank']==rank,'Unexpected test')
                require(int(r['significant'])==int(r['report_bh']!='NA' and float(r['report_bh'])<.05),'Significance mismatch')
                by[r['method']][k]=r
            summary={r['method']:r for r in read(d/'summary.tsv')}
            if not fitted:
                require(not by and not summary and all(r['fitted']=='0' for r in details.values()),'Unexpected tests')
                by={'Wald':{},'QL':{}}
            else:
                require(set(by)==set(summary)=={'Wald','QL'},'Missing method')
                for method,tests in by.items():
                    v=summary[method]
                    require(int(v['eligible'])==len(tests) and int(v['tested'])==sum(r['p']!='NA' for r in tests.values())
                            and int(v['significant'])==sum(int(r['significant']) for r in tests.values()),'Summary mismatch')
            for method,tests in by.items():
                require(tests.keys()==fitted.keys(),'Tests missing')
                x.valid_p(list(tests.values()),'report_bh')
                for k,ix in groups.items():x.valid_p([tests[i] for i in ix if i in tests],'within_group_bh')
                for g in sorted(want):
                    if mode=='focal' and g!=target:continue
                    sub={i:v for i,v in tests.items() if v['taxid']==g}
                    if src:controls[g,method]=sub
                    if mode=='exploratory':controls[g,method,arm]=sub
                    else:
                        both=controls[g,method,arm]
                        require(both.keys()==sub.keys() and all(sub[k][f]==both[k][f] or
                            math.isclose(float(sub[k][f]),float(both[k][f]),abs_tol=1e-12,rel_tol=1e-8)
                            for k in sub for f in ('p','within_group_bh','log2FoldChange')),'Focal and exploratory model mismatch')
                    ref=controls[g,method]
                    def sig(rows,col):return {i for i,v in rows.items() if v[col]!='NA' and float(v[col])<.05}
                    calls=sig(sub,'report_bh')
                    base=sig(ref,'within_group_bh' if mode=='focal' else 'report_bh')
                    common=calls&base
                    matched={k for k in common if float(ref[k]['log2FoldChange'])*float(sub[k]['log2FoldChange'])>0}
                    summaries.append(dict(rank=rank,target=g,arm=arm,mode=mode,method=method,
                        status=details[g]['reason'] if g in details else 'unassigned',assigned=len(groups.get(g,())),off_bin=len(set(groups.get(g,()))-want[g]),tested=sum(r['p']!='NA' for r in sub.values()),
                        calls=len(calls) if sub else 'NA',other_source_calls=len(calls-want[g]) if sub else 'NA',reference=len(base),reference_in_fit=len(set(sub)&base),
                        shared=len(common) if sub else 'NA',same_direction=len(matched) if sub else 'NA',additional=len(calls-base) if sub else 'NA',lost=len(base-calls) if sub else 'NA'))
            for g in sorted(want):
                if mode=='focal' and g!=target:continue
                wald={k:v for k,v in by['Wald'].items() if v['taxid']==g and v['significant']=='1'}
                ql={k:v for k,v in by['QL'].items() if v['taxid']==g and v['report_bh']!='NA'}
                same=sum(float(ql[k]['log2FoldChange'])*float(v['log2FoldChange'])>0 for k,v in wald.items() if k in ql)
                agreement.append(dict(rank=rank,target=g,arm=arm,mode=mode,status=details[g]['reason'] if g in details else 'unassigned',
                    wald_calls=len(wald) if ql else 'NA',ql_calls=sum(v['significant']=='1' for v in ql.values()) if ql else 'NA',
                    wald_same_direction_ql=same if ql else 'NA',ql_min_bh=min((float(v['report_bh']) for v in ql.values()),default='NA')))
    write(dest/'study_de.tsv',summaries)
    write(dest/'methods.tsv',agreement)

if __name__=='__main__':
    destination=Path(sys.argv[1])
    assess(destination)
    expression(destination)
