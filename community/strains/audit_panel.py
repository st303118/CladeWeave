"""Check actual contents of the larger database, including its original-panel prefix."""
from data import *
from collections import Counter,defaultdict
from envrna import sequences
from taxonomy import Taxonomy
from search import parse_header
import json

def scanner(words):
    # An exact match must contain a full interior seed at this grid spacing.
    offsets=defaultdict(list)
    stride=16 if min(map(len,words))<100 else 56
    for w in words:
        require(len(w)>=stride+12,'Short word')
        for k in range(1,stride+1):offsets[w[k:k+12]].append((k,w))
    def matches(seq):
        for i in range(1,len(seq)-11,stride):
            for k,w in offsets.get(seq[i:i+12],()):
                if k<=i and seq.startswith(w,i-k):return True
        return False
    return matches

def audit(tax,blind,panel):
    sourcefile=catalog(json.loads((blind/'public.json').read_text())['sources']==digest(catalog(True)))
    require(digest(sourcefile)==json.loads((blind/'public.json').read_text())['sources'],'Unknown source list')
    tree=Taxonomy(tax/'nodes.dmp',tax/'merged.dmp')
    m=json.loads((panel/'panel.json').read_text())
    forbidden={int(r["species"]) for r in read(sourcefile) if r["role"] not in ("anchor","strain")}
    require(forbidden==set(m['excluded']) and len(forbidden)==20,'Taxid exclusion')
    for p in ['query.fa','mask.tsv']:require(digest(blind/p)==m['queries'][p],'Mask binding')
    aa={line.rstrip().split('\t')[1] for line in (blind/'mask.tsv').read_text().splitlines()}
    nt={v for _,s in sequences(blind/'query.fa') for v in [s,rc(s)]}
    checked=Counter()
    for ext,words in [('faa',aa),('fna',nt)]:
        initial,full=[panel/(x+'.'+ext) for x in ('base','broad')]
        for p in (initial,full):require(m['outputs'][p.name]==digest(p),'Changed panel')
        with initial.open('rb') as a,full.open('rb') as b:
            for chunk in iter(lambda:a.read(2**20),b''):require(chunk==b.read(len(chunk)),'Prefix')
        exact=scanner(words)
        for h,s in proteins(full):
            tid=parse_header(h)[1] if ext=='faa' else int(h.split('taxid=')[1])
            path=tree.path(tid)
            require(path and forbidden.isdisjoint(path),'Source taxon')
            require(not exact(s),'Exact overlap '+h[:50])
            checked[ext]+=1
        require(checked[ext]==m['counts'][ext+'_broad'],'Panel size')
    print(json.dumps(dict(references=checked,source_taxon_or_exact_overlap=0,excluded=sorted(forbidden),
                          checked_peptides=len(aa),checked_DNA_both_strands=len(nt),panel=digest(panel/'panel.json')),indent=2))
if __name__=='__main__':audit(*map(Path,sys.argv[1:]))
