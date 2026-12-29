"""Conservative rank calls when the nearest source may be missing from the panel."""
import argparse
from collections import Counter
from pathlib import Path
import lineage_de as de
from lineage_de import digest, require

VERSION='0.10.0-dev'
# nt fraction, amino acid percent. Two or more distinct named genera, then one.
# Narrower calls also need support at all broader ranks present in the tree.
LIMITS={'phylum':((.85,70),(.90,85)), 'class':((.88,78),(.93,90)),
        'order':((.93,90),(.96,95)), 'family':((.96,95),(.97,97)),
        'genus':((.99,101),(.99,101))}  # DNA required at genus
BROAD=((.85,55),(.85,70))

def protect(row,tree):
    """Only remove memberships. Missing NCBI ranks cannot supply a new label."""
    r=dict(row)
    if r['channel']!='primary':
        require(not any(r[k] for k in de.RANKS) and r['lineage']=='unresolved','Unexpected nonprimary label')
        return r,0,r['channel']
    require(r['lineage']!='unresolved' and not r['recovery_only'],'Invalid primary label')
    taxa={int(t) for t in r['competitors'].split(';') if t}
    nt,aa=float(r['dna_identity']),float(r['protein_percent'])
    require(0<=nt<=1 and 0<=aa<=100,'Out of range similarity')
    genera={tree.ancestor(t,'genus') for t in taxa}-{None}
    n=len(genera)
    def supports(limits):
        x,y=limits[int(n<2)]
        return nt>=x or aa>=y
    reason='retain'
    if not taxa or any(tree.label(t)!=r['lineage'] for t in taxa):
        reason='discordant_or_absent'
    elif not supports(BROAD):
        reason='insufficient_support'
    denied=reason!='retain'
    if denied:
        r.update(channel='unresolved',lineage='unresolved')
    for k,limits in LIMITS.items():
        ancestors={tree.ancestor(t,k) for t in taxa}
        if not r[k]:
            if ancestors-{None}:denied=True
            continue
        require(ancestors=={int(r[k])},'Unexpected rank assignment')
        if denied or not supports(limits):
            r[k]=''
            r[k+'_reason']='withheld_parent' if denied else 'withheld_similarity'
            denied=True
    return r,n,reason

def apply(assignments,taxonomy,out,groups=de.DEFAULT_GROUPS):
    manifest=de.load(assignments/'run.json')
    identities={k:digest(p) for k,p in [('nodes',taxonomy/'nodes.dmp'),('merged',taxonomy/'merged.dmp'),('groups',groups)]}
    require(identities==manifest['taxonomy'],'Use the original taxonomy and group map')
    tree=de.Tree(taxonomy,groups)
    path=assignments/'assignments.tsv'
    parent=digest(assignments/'run.json')
    channels=Counter()
    ranks={k:Counter() for k in de.RANKS}
    with de.staging(out) as tmp:
        def rows():
            checked=de.labels(assignments,'class','exploratory',None)
            # Validate through the final ID and preserve the original order.
            from itertools import zip_longest
            for a,b in zip_longest(de.table(path),checked):
                require(a and b and a['id']==b[0],'Invalid input')
                r,n,reason=protect(a,tree)
                channels[r['channel']]+=1
                for k in de.RANKS:ranks[k][r[k] or 'unassigned']+=1
                yield r,n,reason
        f=tmp/'assignments.tsv'
        log=tmp/'decisions.tsv'
        def emit():
            import csv
            with log.open('w',newline='') as stream:
                w=csv.writer(stream,delimiter='\t',lineterminator='\n')
                w.writerow(['id','named_genera','decision','previous_lineage',*de.RANKS])
                for (r,n,reason),a in zip(rows(),de.table(path)):
                    w.writerow([a['id'],n,reason,a['lineage'],*[a[k] for k in de.RANKS]])
                    yield [r[k] for k in de.FIELDS]
        de.write_tsv(f,de.FIELDS,emit())
        require(digest(path)==manifest['output'] and parent==digest(assignments/'run.json')
                and sum(channels.values())==manifest['queries'],'Input changed')
        de.save(tmp/'run.json',dict(version=de.VERSION,policy=VERSION,source=digest(Path(__file__)),
                parent=parent,input=manifest['output'],taxonomy=identities,channels=channels,ranks=ranks,
                queries=manifest['queries'],fasta=manifest['fasta'],output=digest(f),audit=digest(log)))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['assignments','taxonomy','out']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--groups',type=Path,default=de.DEFAULT_GROUPS)
    apply(**vars(p.parse_args()))
