"""Count exact whole-query nucleotide overlaps and identical proteins for complete held-out CDS."""
from build_panel import *
from inputs_public import tr
from collections import defaultdict

def check(panel,out,*queries):
    p=de.load(panel/'panel.json')
    lookup=defaultdict(set)
    aaseq=defaultdict(set)
    seen=set()
    for f in queries:
        for k,s in de.sequences(f):
            require(k not in seen,'Duplicate ID')
            seen.add(k)
            lookup[s].add(k)
            lookup[s.translate(str.maketrans('ACGTRYMKWSBDHVN','TGCAYRKMWSVHDBN'))[::-1]].add(k)
            if k.startswith('b'):
                aa=tr(s)
                require(aa.endswith('*') and '*' not in aa[:-1],'Unexpected CDS')
                aaseq[aa[:-1]].add(k)
    matches={}
    for ext,index in [('fna',lookup),('faa',aaseq)]:
        name='broad.'+ext
        require(digest(panel/name)==p['outputs'][name],'Database mismatch')
        hits=set()
        for h,s in proteins(panel/name):
            if s in index:hits.update(index[s])
        matches[ext]=sorted(hits)
    de.save(out,dict(overlap=matches,queries=len(seen),panel=digest(panel/'panel.json'),sequences=[digest(q) for q in queries]))

if __name__=='__main__':check(*map(Path,sys.argv[1:]))
