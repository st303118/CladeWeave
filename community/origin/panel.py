"""Extend a pinned public panel after excluding all challenge species and exact matches."""
from inputs_public import *
from taxonomy import Taxonomy
from challenge import exclude
from envrna import sequences
from search import parse_header, staging
from collections import Counter
import json

def added(root,kind):
    for e in read(HERE/'competitors.tsv'):
        tid=int(e['taxid'])
        for _,ident,acc,s,aa in coding(root,e):
            typ='ref' if '_' in acc else 'gb'
            if kind=='faa':
                h=f"{typ}|{acc}|{tid} translated CDS OS={e['organism']}"
                if not re.fullmatch(r'(?:[A-Z]{3}[0-9]{5,}|[A-Z]{2}_\d+)\.\d+',acc):continue
                yield h,aa
            else:
                yield 'additional_'+ident+' taxid='+str(tid),s

def build(previous,tax,blind,out,root):
    old=json.loads((previous/'panel.json').read_text())
    require(digest(previous/'panel.json')==digest(HERE.parent/'mixtures/panel.json'),'Panel identity')
    files=json.loads((blind/'public.json').read_text())['files']
    for p in ['mask.tsv','query.fa']:require(digest(blind/p)==files[p],p)
    queries=dict(sequences(blind/'query.fa'))
    require(len(queries)==10180,'Query size')
    dna=exclude({v for s in queries.values() for v in (s,rc(s))},70,16)
    aa=exclude({s for k,s in csv.reader((blind/'mask.tsv').open(),delimiter='\t')},18,10)
    tree=Taxonomy(tax/'nodes.dmp',tax/'merged.dmp')
    banned=set()
    for e in read(HERE/'sources.tsv'):
        t=int(e['taxid'])
        require(int(e['species']) in tree.path(t) and (tree.label(t) or 'outside')==e['group'],'Source taxonomy')
        banned.add(int(e['species']))
    inputs={e['assembly']:digest(source(root,e,'cds')) for e in read(HERE/'competitors.tsv')}
    counts=Counter()
    extras=Counter()
    with staging(out) as work:
        for kind,scan in [('faa',aa),('fna',dna)]:
            inp=previous/('broad.'+kind)
            require(digest(inp)==old['outputs'][inp.name],'Parent panel changed')
            seen=set()
            with (work/('base.'+kind)).open('w') as a,(work/('broad.'+kind)).open('w') as b:
                for extra,records_ in [(False,proteins(inp)),(True,added(root,kind))]:
                    for h,s in records_:
                        key,t=parse_header(h)[:2] if kind=='faa' else (h.split()[0],int(h.split('taxid=')[1]))
                        path=tree.path(t)
                        if not path or banned.intersection(path):
                            counts[kind+'_taxon']+=1
                            continue
                        if key in seen:
                            require(extra,'Repeated parent accession')
                            counts[kind+'_repeated']+=1
                            continue
                        if scan(s):
                            counts[kind+'_overlap']+=1
                            continue
                        seen.add(key)
                        line='>'+h+'\n'+s+'\n'
                        if extra:extras[kind+'_'+str(t)]+=1
                        else:
                            a.write(line)
                            counts[kind+'_base']+=1
                        b.write(line)
                        counts[kind+'_broad']+=1
            for e in read(HERE/'competitors.tsv'):
                require(extras[kind+'_'+e['taxid']]>100, 'Insufficient additions for '+e['assembly'])
        meta=dict(counts=counts,additions=extras,excluded=sorted(banned),original=digest(previous/'panel.json'),
                  inputs=inputs,queries=files,outputs={p.name:digest(p) for p in work.iterdir()})
        (work/'panel.json').write_text(json.dumps(meta,indent=2,sort_keys=True))
        print(counts,flush=True)
if __name__=='__main__':build(*map(Path,sys.argv[1:]))
