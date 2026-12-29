"""Paired error audit of the optional recovery profile on mixed-origin CDS tests."""
import csv, gzip, json, sys
from pathlib import Path
from collections import Counter, defaultdict
from itertools import zip_longest
from score import catalogs
from sensitive import verified, recovery
from search import require, digest, staging
from envrna import write_tsv

def rows(p):
    with p.open() as f:yield from csv.DictReader(f,delimiter='\t')


def compare(base, new):
    h,b = verified(base)
    _,s = verified(new)
    require(h==s['baseline_sha256'] and b['target']==s['target'] and b['mode']==s['mode']=='both',
            'Mismatched input or modes')
    for a,c in zip_longest(catalogs(base,b['target']),catalogs(new,b['target'])):
        require(a and c,'Unequal catalog size')
        old = a.pop('lineage')
        group = c.pop('lineage')
        reason = c.pop('info:recovery')
        require(old==a.pop('call:combined')==c.pop('info:baseline')
                and group==c.pop('call:sensitive') and a.pop('basis')==a['info:tier']
                and c.pop('basis')==('recovered' if reason else a['info:tier'])
                and a==c and recovery(a)==reason
                and ((reason and old=='unresolved' and group==a['info:candidate'])
                     or (not reason and old==group)),'Catalog or evidence changed')
        yield a,old,group,reason


def assess(test,base,new,out,previous=None):
    manifest=json.loads((test/'challenge.json').read_text())
    rec=json.loads((base/'run.json').read_text())
    m=manifest['output_sha256']
    require(m['truth.tsv']==digest(test/'truth.tsv') and m['queries.fa']==rec['input_sha256']['fasta']
            and m['panel.faa']==rec['db']['source_sha256'] and m['panel.fna']==rec['nt_search']['reference'],
            'Wrong test inputs')
    truth={r['id']:r for r in rows(test/'truth.tsv')}
    loci={(r['taxid'],r['locus']) for r in truth.values()}
    fresh=manifest.get('omitted_loci',0)==6300
    if fresh:
        omitted={(r['taxid'],r['locus']) for n in ['first','second'] for r in rows(previous/n/'truth.tsv')}
        require(len(omitted)==6300 and not (loci & omitted),'Repeated development locus')
    require(len(loci)==manifest['loci']==(7650 if fresh else 3150),'Bad loci')
    totals=Counter(r['sample'] for r in truth.values())
    require(totals==dict(balanced=2000,short=2000,rare=5000 if fresh else 500,absent=450,
                         outside=200,shuffled=2000),'Test composition')
    target=rec['target']
    counts=Counter()
    taxa=Counter()
    added=Counter()
    predictions=[]
    for a,old,g,rule in compare(base,new):
        k=a['transcript_id']
        t=truth.pop(k)
        sample,real=t['sample'],t['origin']
        for arm,label in [('baseline',old),('sensitive',g)]:
            counts[sample,arm,real,label]+=1
            taxa[sample,t['taxid'],real,arm,label]+=1
        if rule:added[sample,rule,g,real==g]+=1
        predictions.append([k,sample,t['taxid'],t['locus'],real,old,g,rule])
    require(not truth,'Incomplete classification')
    def pc(a,b):return round(100*a/b,3) if b else ''
    metrics=[]
    for sample in sorted(totals):
        for arm in ('baseline','sensitive'):
            pairs=[(x,y,n) for (s,method,x,y),n in counts.items() if s==sample and method==arm]
            for name in ['ALL']+sorted({x for x,y,n in pairs}|{y for x,y,n in pairs if y!='unresolved'}|{target}):
                den=sum(n for x,y,n in pairs if name in ('ALL',x))
                assigned=sum(n for x,y,n in pairs if name in ('ALL',y) and y!='unresolved')
                ok=sum(n for x,y,n in pairs if x==y and name in ('ALL',x))
                unknown=sum(n for x,y,n in pairs if name in ('ALL',x) and y=='unresolved')
                scored=sample not in ('outside','shuffled')
                metrics.append([sample,arm,name,den,ok,den-ok-unknown,unknown,assigned,assigned-ok,
                                pc(ok,den) if scored else '',pc(ok,assigned) if scored else ''])
    with staging(out) as stage:
        write_tsv(stage/'metrics.tsv','sample method group true_n correct wrong unresolved predictions false_positives recall_pct precision_pct'.split(),metrics)
        write_tsv(stage/'predictions.tsv','query sample taxid locus truth baseline sensitive rule'.split(),predictions)
        write_tsv(stage/'by_source.tsv','sample taxid truth method prediction queries'.split(),[(*k,v) for k,v in sorted(taxa.items())])
        write_tsv(stage/'added.tsv','sample rule group correct wrong'.split(),[(*k,added[k+(True,)],added[k+(False,)]) for k in sorted({t[:3] for t in added})])
        write_tsv(stage/'confusion.tsv','sample method truth prediction queries'.split(),[(*k,v) for k,v in sorted(counts.items())])
        (stage/'audit.json').write_text(json.dumps(dict(queries=len(predictions),loci=len(loci),omitted_loci=manifest.get('omitted_loci',0),
            paired_catalogs=True,baseline=digest(base/'run.json'),sensitive=digest(new/'run.json'),
            files={p.name:digest(p) for p in stage.iterdir()}),indent=2))
    for line in metrics:
        if line[2] in ('ALL',target):print(*line)
if __name__=='__main__':assess(*map(Path,sys.argv[1:]))
