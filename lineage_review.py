"""Describe the contribution of narrower assignments to a tested lineage."""
from collections import defaultdict
from statistics import median
from pathlib import Path
import argparse,math
from lineage_de import load,table,digest,require,labels,write_tsv,save,staging

FINER={'genus':None,'family':'genus','order':'family','class':'family','phylum':'class'}

def shares(assignments,samples,counts,rank,mode,taxid):
    keep={q:g for q,_,g in labels(assignments,rank,mode,taxid)}
    lower=FINER[rank]
    ids={r['id']:(r[lower] or 'unresolved') if lower else 'unassessed' for r in table(assignments/'assignments.tsv')}
    conditions=defaultdict(list)
    names=[]
    for i,r in enumerate(table(samples)):
        require(r['sample'] and r['sample'] not in names and r['condition'],'Invalid sample')
        conditions[r['condition']].append(i)
        names.append(r['sample'])
    require(len(conditions)>1,'At least two conditions required')
    bins=defaultdict(lambda:[0.]*len(names))
    totals=defaultdict(lambda:[0.]*len(names))
    seen=set()
    for r in table(counts):
        k=r['id']
        require(k in keep and k not in seen and set(r)==set(names)|{'id'},'Count ID or sample mismatch')
        seen.add(k)
        g=keep[k]
        if g:
            for i,s in enumerate(names):
                val=float(r[s])
                require(math.isfinite(val) and val>=0,'Invalid fragment estimate')
                bins[g,ids[k]][i]+=val
                totals[g][i]+=val
    require(seen==set(keep),'Missing transcript')
    profile=[]
    changes=[]
    for (g,b),mass in sorted(bins.items()):
        status='no_species_resolution' if not lower else 'no_narrower_call' if b=='unresolved' else 'assigned_subset'
        fractions=[n/d if d>0 and lower else None for n,d in zip(mass,totals[g])]
        medians={}
        for arm,indices in conditions.items():
            for i in indices:
                profile.append([rank,g,lower or 'none',b,status,names[i],arm,mass[i],totals[g][i],
                                fractions[i] if fractions[i] is not None else 'NA'])
            valid=[fractions[i] for i in indices if fractions[i] is not None]
            medians[arm]=median(valid) if len(valid)==len(indices) else None
        baseline=next(iter(medians))
        a=medians[baseline]
        for arm,x in list(medians.items())[1:]:
            delta=(x-a)*100 if a is not None and x is not None else 'NA'
            changes.append([rank,g,lower or 'none',b,status,baseline,arm,a if a is not None else 'NA',
                            x if x is not None else 'NA',delta])
    return profile,changes

def review(fit,assignments,samples,counts,out):
    info=load(fit/'run.json')
    paths=dict(assignments=assignments/'assignments.tsv',rank_receipt=assignments/'run.json',samples=samples,counts=counts)
    require(all(digest(p)==info['inputs'][k] for k,p in paths.items()),'Inputs differ from fitted analysis')
    require(all(digest(fit/k)==h for k,h in info['outputs'].items()),'Model results changed')
    prof,delta=shares(assignments,samples,counts,info['rank'],info['mode'],info['taxid'])
    common='rank taxid finer_rank subgroup status '
    with staging(out) as dest:
        write_tsv(dest/'shares.tsv',(common+'sample condition estimated_fragments group_total fraction').split(),prof)
        write_tsv(dest/'changes.tsv',(common+'baseline contrast median_baseline median_contrast difference_pp').split(),delta)
        save(dest/'review.json',dict(analysis=digest(fit/'run.json'),source=digest(Path(__file__)),
            scope='All assigned transcripts before filtering. Fragment proportions can reflect expression, membership or mapping. Species turnover within a genus remains unresolved.',
            outputs={p.name:digest(p) for p in dest.iterdir()}))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['fit','assignments','samples','counts','out']:p.add_argument('--'+k,required=True,type=Path)
    review(**vars(p.parse_args()))
