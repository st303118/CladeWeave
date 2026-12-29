"""Mask query species and exact matches in the previously tested paired panels."""
from data import *
from taxonomy import Taxonomy
from challenge import exclude
from search import parse_header, staging
from envrna import sequences
from collections import Counter
import json

def build(previous,tax,blind,out):
    old=json.loads((previous/'panel.json').read_text())
    require(digest(previous/'panel.json')==digest(HERE8.parent/'relatives/audit/panel.json'),'Incorrect panel')
    files=json.loads((blind/'public.json').read_text())['files']
    for p in ['mask.tsv','query.fa']:require(digest(blind/p)==files[p],p)
    queries=dict(sequences(blind/'query.fa'))
    require(len(queries)==4880,'Incorrect queries')
    N={s for q in queries.values() for s in (q,rc(q))}
    words={s for k,s in csv.reader((blind/'mask.tsv').open(),delimiter='\t')}
    P=exclude(words,18,10)
    D=exclude(N,70,16)
    sourcefile=catalog(json.loads((blind/'public.json').read_text())['sources']==digest(catalog(True)))
    require(digest(sourcefile)==json.loads((blind/'public.json').read_text())['sources'],'Unknown source list')
    tree=Taxonomy(tax/'nodes.dmp',tax/'merged.dmp')
    banned=set()
    genera=set()
    for e in csv.DictReader(sourcefile.open(),delimiter='\t'):
        if e['role'] in ('anchor','strain'):continue
        t=int(e['taxid'])
        require(int(e['species']) in tree.path(t) and (tree.label(t) or 'outside')==e['lineage'],'Source group')
        banned.add(int(e['species']))
        genera.update(tree.genera.intersection(tree.path(t)))
    counts=Counter()
    relatives=Counter()
    with staging(out) as work:
        for kind,scan in [('faa',P),('fna',D)]:
            n=old['counts'][kind+'_base']
            total=0
            prefix=hashlib.sha256()
            inp=previous/('broad.'+kind)
            require(digest(inp)==old['outputs'][inp.name],'Mismatched broad panel')
            with (work/('base.'+kind)).open('w') as a,(work/('broad.'+kind)).open('w') as b:
                for h,s in proteins(inp):
                    total+=1
                    line='>'+h+'\n'+s+'\n'
                    if total<=n:prefix.update(line.encode())
                    t=parse_header(h)[1] if kind=='faa' else int(h.split('taxid=')[1])
                    path=tree.path(t)
                    if not path or banned.intersection(path):
                        counts[kind+'_taxon']+=1
                        continue
                    if scan(s):
                        counts[kind+'_overlap']+=1
                        continue
                    for g in genera.intersection(path):relatives[kind+'_'+str(g)]+=1
                    if total<=n:
                        a.write(line)
                        counts[kind+'_base']+=1
                    counts[kind+'_broad']+=1
                    b.write(line)
            require(total==old['counts'][kind+'_broad'] and prefix.hexdigest()==old['outputs']['base.'+kind],'Prefix')
        report=dict(counts=counts,retained_congeners=relatives,excluded=sorted(banned),original=digest(previous/'panel.json'),
                    queries=files,outputs={f.name:digest(f) for f in work.iterdir()})
        (work/'panel.json').write_text(json.dumps(report,indent=2,sort_keys=True))
        print(counts,flush=True)
if __name__=='__main__':build(*map(Path,sys.argv[1:]))
