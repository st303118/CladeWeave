"""Build a separate strain panel. These sequences never enter the lineage search."""
from inputs_public import *
from search import staging
from envrna import write_tsv
import json
from collections import Counter

def prepare(root,out):
    sources={r['taxid']:r for r in read(HERE/'sources.tsv')}
    counts=Counter()
    with staging(out) as d:
        rows=[]
        with (d/'reference.fa').open('w') as f:
            for e in read(HERE/'anchors.tsv'):
                t=e['taxid']
                q=sources[t]
                require(e['sample']!=q['sample'] and e['assembly']!=q['assembly'] and e['species']==q['species'],'Same sample or unrelated reference')
                if q['kind']=='cds':
                    seqs=((name,s) for _,name,_,s,_ in coding(root,e))
                else:
                    seqs=((h.split()[0],s) for h,s in proteins(source(root,e,'rna'))
                          if '[gbkey=mRNA]' in h and re.fullmatch('[ACGT]+',s))
                for name,s in seqs:
                    f.write('>'+t+'_'+name+' taxid='+t+'\n'+s+'\n')
                    counts[t]+=1
                require(counts[t]>500,'Anchor size')
                rows.append([t,q['organism'].split()[0],q['group'],e['sample'],e['assembly']])
        write_tsv(d/'species.tsv','taxid genus lineage biosample assembly'.split(),rows)
        (d/'receipt.json').write_text(json.dumps(dict(counts=counts,reference=digest(d/'reference.fa'),species=digest(d/'species.tsv')),indent=2))
        print(counts)
if __name__=='__main__':prepare(*map(Path,sys.argv[1:]))
