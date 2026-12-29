"""Recount the expanded primary profile and disjoint review candidates by source split."""
from pathlib import Path
from collections import Counter
import json,sys
from score_transfer import read,require,digest,role,write_tsv,UNKNOWN,pc,staging


def summary(scores,review,out):
    manifest=json.loads((review/'review.json').read_text())
    for name,h in manifest['files'].items():require(h==digest(review/name),'Export changed')
    allrows={r['transcript_id']:r for r in read(review/'catalog.tsv.gz')}
    recovery={r['transcript_id']:r for r in read(review/'recovery_only.tsv.gz')}
    require(len(allrows)==manifest['queries']==19800 and
            {k:r for k,r in allrows.items() if r['channel']=='recovery_only'}==recovery,'Invalid export')
    for mode in ('focal','exploratory'):
        focus=manifest['target'] if mode=='focal' else None
        groups=Counter((r['channel'],r['lineage'],role(r['lineage'],focus)) for r in allrows.values())
        require(groups=={(r['channel'],r['lineage'],r['role']):int(r['transcripts']) for r in read(review/(mode+'.tsv'))},'Mismatched roles')
    plan=json.loads((scores/'checks.json').read_text())
    require(plan['scores']['predictions.tsv']==digest(scores/'predictions.tsv'),'Predictions changed')
    ids=set()
    counts=Counter()
    rows=[]
    for t in read(scores/'predictions.tsv'):
        key=t['id']
        require(key not in ids,'Duplicate query')
        ids.add(key)
        r=allrows[key]
        require(t['broad_upper']==r['primary_lineage'] and t['paired']==r['paired_lineage']
                and t['channel']==r['paired_channel'] and t['reason']==r['paired_reason'],'Different profile')
        c,g=r['channel'],r['lineage']
        if c=='primary':
            require(t['broad_upper']==g and g!=UNKNOWN and key not in recovery,'Incorrect primary row')
        elif c=='recovery_only':
            require(t['broad_upper']==UNKNOWN and t['recovered']==g and g!=UNKNOWN,'Incorrect addition')
            rows.append([key,t['sample'],t['taxid'],t['origin'],g,t['reason']])
        else:require(c=='unresolved' and t['broad_upper']==g==UNKNOWN,'Unrecognized channel')
        s=t['sample']
        for block in ([s,'coding'] if s in ('balanced','rare','absent') else [s]):
            counts[block,c,t['origin'],g]+=1
    require(len(ids)==plan['queries'],'Absent predictions')
    tab=[]
    for s in sorted({k[0] for k in counts}):
        for c in ('primary','recovery_only','unresolved'):
            vals=[(x,g,n) for (a,b,x,g),n in counts.items() if a==s and b==c]
            n=sum(v for x,g,v in vals)
            ok=sum(v for x,g,v in vals if g==x)
            focal=sum(v for x,g,v in vals if g==manifest['target'])
            true=sum(v for x,g,v in vals if x==g==manifest['target'])
            tab.append([s,c,n,ok if c!='unresolved' else '',n-ok if c!='unresolved' else '',
                        pc(ok,n) if c!='unresolved' and s not in ('outside','shuffled') else '',focal,true])
    with staging(out) as dest:
        write_tsv(dest/'channels.tsv','sample channel n correct wrong precision_pct focal_calls focal_correct'.split(),tab)
        write_tsv(dest/'recovery_only.tsv','id sample taxid origin prediction reason'.split(),rows)
        (dest/'audit.json').write_text(json.dumps(dict(queries=len(ids),recovery_only=len(rows),overlap=0,
            export=manifest,checked_modes=['focal','exploratory'],predictions=plan['scores']['predictions.tsv'],
            outputs={p.name:digest(p) for p in dest.iterdir()}),indent=2)+'\n')


if __name__=='__main__':summary(*map(Path,sys.argv[1:]))
