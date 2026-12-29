"""Validate source labels and check for test sequences inside either database."""
from pathlib import Path
import csv, json, re, sys
from collections import Counter, defaultdict
from prepare import sources
from challenge import rc, tr
from panels import input_file
from search import require, proteins, parse_header, digest
from taxonomy import Taxonomy
from envrna import sequences


def scan(words):
    # Index words by a middle seed for each alignment to a 17-position grid.
    lookup = defaultdict(list)
    require(min(map(len, words))>=60, 'Word length')
    for w in words:
        for k in range(11,28):
            lookup[w[k:k+13]].append((k,w))
    def match(s):
        for i in range(11,len(s)-12,17):
            for k,w in lookup.get(s[i:i+13],()):
                if i>=k and s.startswith(w,i-k):return True
        return False
    return match


def check(inputs,tax,root):
    tree=Taxonomy(tax/'nodes.dmp',tax/'merged.dmp')
    manifest=json.loads((root/'panel.json').read_text())
    require(manifest['mode']=='challenge' and manifest['sources_sha256']==digest(Path(__file__).with_name('sources.tsv')), 'Panel type or source list changed')
    for name,h in manifest['outputs'].items():require(digest(root/name)==h,'Panel changed '+name)
    for name,h in manifest['inputs'].items():require(digest(inputs/name)==h,'Source changed '+name)
    q=dict(sequences(root/'queries.fa'))
    with (root/'truth.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
    require(len(rows)==len(q)==19800 and set(q)=={r['id'] for r in rows},'Query identities')
    parts=Counter(r['sample'] for r in rows)
    require(parts==dict(balanced=4900,short=4900,rare=3300,absent=1100,shuffled=4900,outside=700),'Mixture')
    require(sum(r['sample']=='rare' and r['origin']=='Rhodophyta' for r in rows)==33 and
            not any(r['sample']=='absent' and r['origin']=='Rhodophyta' for r in rows),'Target spikes')
    sets=defaultdict(dict)
    for r in rows:
        key=(r['assembly'],r['locus'])
        require(r['sample'] not in sets[key],'Repeated locus in mixture')
        sets[key][r['sample']]=r
    require(len(sets)==10000,'Locus count')
    deny={}
    aa=set()
    nt=set()
    n=0
    for e in sources():
        if e['use']!='test':continue
        tid=int(e['taxid'])
        genus=tree.genera.intersection(tree.path(tid))
        if tid==483367:
            require(not genus and 483366 in tree.path(tid),'Pavlovales clade')
            deny[tid]=483366
        else:
            deny[tid],=genus
        subset={loc:v for (asm,loc),v in sets.items() if asm==e['assembly']}
        require(len(subset)>=350,'Missing public species')
        sequences_by_id={}
        for h,s in proteins(input_file(inputs,e,'cds_from_genomic.fna')):
            acc=re.search(r'\[protein_id=([^\]]+)\]',h)
            if acc:sequences_by_id[acc[1]]=(h,s)
        for loc,variants in subset.items():
            if len(variants)==3:require(set(variants)=={'balanced','short','shuffled'},'Pair missing')
            else:require(len(variants)==1 and next(iter(variants)) in ('rare','absent','outside'),'Mixture reuse')
            acc,={r['accession'] for r in variants.values()}
            header,s=sequences_by_id[acc]
            require('GeneID:'+loc in header or '[locus_tag='+loc+']' in header,'Locus mismatch')
            peptide=tr(s)
            require(peptide.endswith('*') and '*' not in peptide[:-1],'Not a complete CDS')
            aa.add(peptide[:-1])
            for test,r in variants.items():
                require(int(r['taxid'])==tid and r['origin']==('control' if test=='shuffled' else tree.label(tid) or 'outside'),'Taxon label')
                x=q[r['id']]
                if test=='shuffled':
                    y=q[variants['short']['id']]
                    require(Counter(x) in (Counter(y),Counter(rc(y))) and x not in (y,rc(y)),'Invalid control')
                elif test=='short':
                    require(len(x)==180 and (x in s or rc(x) in s),'Fragment origin')
                    aa.add(tr(x if x in s else rc(x)))
                else:require(x in (s,rc(s)),'CDS origin')
                nt.update([x,rc(x)])
                n+=1
    require(n==19800 and deny=={int(k):v for k,v in manifest['excluded'].items()},'Test coverage')
    counts=Counter()
    for ext,words in [('faa',aa),('fna',nt)]:
        a=root/('base.'+ext)
        b=root/('broad.'+ext)
        with a.open('rb') as f,b.open('rb') as g:
            for chunk in iter(lambda:f.read(1048576),b''):require(chunk==g.read(len(chunk)),'Base is not a prefix')
        matches=scan(words)
        for h,s in proteins(b):
            tid=parse_header(h)[1] if ext=='faa' else int(h.split('taxid=')[1])
            path=tree.path(tid)
            require(path and set(deny.values()).isdisjoint(path),'Test lineage in panel')
            require(not matches(s),'Leaked sequence '+h[:40])
            counts[ext]+=1
        require(counts[ext]==sum(manifest['counts'][ext+'_'+i] for i in ('base','addition')),'Reference count')
    print(json.dumps(dict(queries=n,distinct_loci=len(sets),tested_species=len(deny),references=counts,
                          excluded_nodes=deny,exact_overlaps=0,sha256=digest(root/'panel.json')),indent=2))

if __name__=='__main__':check(*map(Path,sys.argv[1:]))
