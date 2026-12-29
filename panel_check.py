"""Require both reference files to retain every parent record, including its identity and sequence."""
from pathlib import Path
import argparse,hashlib
from search import digest,proteins,require,staging
from lineage_de import save

def compare(base,expanded,out,queries=()):
    require(base!=expanded,'Same panel')
    lookup={}
    for query in queries:
        from envrna import sequences
        for k,s in sequences(query):
            for x in [s,s.translate(str.maketrans('ACGTRYMKWSBDHVN','TGCAYRKMWSVHDBN'))[::-1]]:
                lookup.setdefault(x,set()).add(k)
    matched=set()
    arms={}
    for suffix in ('faa','fna'):
        a=Path(str(base)+'.'+suffix)
        b=Path(str(expanded)+'.'+suffix)
        before=[digest(a),digest(b)]
        def key(h,s):return hashlib.sha256((h+'\n'+s).encode()).digest()
        seen=set()
        for h,s in proteins(a):
            x=key(h,s)
            require(x not in seen,'Repeated parent record')
            seen.add(x)
        n=len(seen)
        total=0
        for h,s in proteins(b):
            total+=1
            seen.discard(key(h,s))
            if suffix=='fna' and s in lookup:matched.update(lookup[s])
        require(n and total>n and not seen and before==[digest(a),digest(b)],'The second panel must extend the first')
        arms[suffix]=dict(base=before[0],expanded=before[1],parent_count=n,expanded_count=total)
    with staging(out) as tmp:
        save(tmp/'nested.json',dict(source=digest(Path(__file__)),arms=arms,exact_dna=sorted(matched),
                               queries=[digest(q) for q in queries]))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('base','expanded','out'):p.add_argument('--'+k,required=True,type=Path)
    p.add_argument('--queries',nargs='*',type=Path,default=[])
    compare(**vars(p.parse_args()))
