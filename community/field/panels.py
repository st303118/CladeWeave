"""Remove complete classes from both search panels and audit retained record pairs."""
from bench import *
from collections import Counter
from itertools import zip_longest

def build(folder,tax,out):
    manifest=de.load(BASE/'panel.json')
    tree=de.Tree(tax)
    omit=set(PLAN['exclude_class'])
    keep={}
    sources={int(r['taxid']):r['class'] for r in read(HERE/'origins.tsv')}
    for t,cl in sources.items():
        require(str(tree.ancestor(t,'class'))==cl,'Unexpected NCBI class')
        keep[t]=cl not in omit
    with staging(out) as tmp:
        summary=dict(original=manifest['outputs'],outputs={},classes={},omitted=sorted(omit))
        for arm in ('base','broad'):
            aa,dna=[arm+'.'+suffix for suffix in ('faa','fna')]
            for f in [aa,dna]:require(digest(folder/f)==manifest['outputs'][f],'Original panel mismatch')
            before,after=Counter(),Counter()
            with (folder/aa).open('rb') as a,(folder/dna).open('rb') as b,(tmp/aa).open('xb') as x,(tmp/dna).open('xb') as y:
                for ha,hb in zip_longest(a,b):
                    sa,sb=next(a),next(b)
                    _,pid,taxid=ha.split()[0].split(b'|')
                    t=int(taxid)
                    require(ha.startswith((b'>gb|',b'>ref|')) and hb.rstrip()==b'>'+pid+b' taxid='+taxid and
                            not sa.startswith(b'>') and not sb.startswith(b'>'),'Mismatched reference pair')
                    before[sources[t]]+=1
                    if keep[t]:
                        after[sources[t]]+=1
                        x.write(ha+sa)
                        y.write(hb+sb)
            require(sum(before.values())==manifest[arm] and omit<=before.keys() and
                    after=={cl:n for cl,n in before.items() if cl not in omit},'Incomplete withdrawal')
            summary['classes'][arm]=dict(before=before,after=after)
            for f in [aa,dna]:summary['outputs'][f]=digest(tmp/f)
        de.save(tmp/'panel.json',summary)
if __name__=='__main__':build(*map(Path,sys.argv[1:]))
