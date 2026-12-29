"""Three nested search panels. Remove both source genera, then restore other species only."""
from pathlib import Path
import sys,collections,csv
HERE=Path(__file__).resolve().parent
S=HERE.parents[1]
sys.path[:0]=[str(S),str(HERE.parent/'origin')]
from inputs_public import coding,source,read,proteins
import lineage_de as de
from search import require,digest,parse_header,staging
NEG={51714,1274662,267566,29204}
def make(inputs,previous,tax,out):
    tree=de.Tree(tax)
    m=de.load(previous/'panel.json')
    require(digest(previous/'panel.json')=='474e0dca210ba9a4b6f3e19caf12bd29f97778af56224608ebb17908bcf6e5c7','Unexpected starting panel')
    target={3702,2675547}
    genera={tree.ancestor(t,'genus') for t in target}
    require(genera=={3701,3071},'Unexpected taxonomy')
    rows=list(read(HERE/'sources.tsv'))
    require(len({r['sample'] for r in rows})==len(rows)==6,'Sources')
    data={}
    for r in rows:
        t=int(r['taxid'])
        require(tree.label(t)=='green_plants' and not set(tree.path(t))&(target|NEG)
            and (tree.ancestor(t,'genus') in genera)==(r['role']=='near'),'Wrong reference')
        data[r['assembly']]=digest(source(inputs,r,'cds'))
    stats={}
    with staging(out) as tmp:
        for ext in ('faa','fna'):
            parent=previous/('broad.'+ext)
            require(digest(parent)==m['outputs'][parent.name],'Damaged input')
            seen=set()
            counts=collections.Counter()
            skipped=collections.Counter()
            with (tmp/('base.'+ext)).open('w') as base,(tmp/('far.'+ext)).open('w') as far,(tmp/('near.'+ext)).open('w') as near:
                for h,s in proteins(parent):
                    key,t=parse_header(h)[:2] if ext=='faa' else (h.split()[0],int(h.split('taxid=')[1]))
                    path=set(tree.path(t))
                    require(path and key not in seen,'Untraceable or duplicate parent')
                    if path&(NEG|target) or 3701 in path or (3071 in path and (3076 in path or t==3071)):
                        skipped[t]+=1
                        continue
                    seen.add(key)
                    line='>'+h+'\n'+s+'\n'
                    near.write(line)
                    if not path&genera:
                        base.write(line)
                        far.write(line)
                        counts['background']+=1
                    else:counts['restored']+=1
                require(len(seen)+sum(skipped.values())==sum(m['classes'][parent.name].values()),'Length mismatch')
                for r in rows:
                    for loc,ident,acc,seq,aa in coding(inputs,r):
                        if ext=='faa':
                            h=('ref' if '_' in acc else 'gb')+'|'+acc+'|'+r['taxid']+' translated CDS OS='+r['organism']
                            key=parse_header(h)[0]
                            s=aa
                        else:
                            key='fine_'+acc
                            h=key+' taxid='+r['taxid']
                            s=seq
                        require(key not in seen,'Duplicate '+key)
                        seen.add(key)
                        near.write('>'+h+'\n'+s+'\n')
                        if r['role']=='far':far.write('>'+h+'\n'+s+'\n')
                        counts[r['assembly']]+=1
                    require(counts[r['assembly']]>0,'Empty source')
            stats[ext]=dict(count=counts,skipped=skipped)
        for r in rows:require(stats['faa']['count'][r['assembly']]==stats['fna']['count'][r['assembly']],'Unequal counts')
        de.save(tmp/'build.json',dict(stats=stats,excluded=sorted(NEG|target),genera=sorted(genera),
            source=digest(HERE/'sources.tsv'),inputs=data,parent=digest(previous/'panel.json'),
            taxonomy=digest(tax/'nodes.dmp'),outputs={p.name:digest(p) for p in tmp.iterdir()}))
if __name__=='__main__':make(*map(Path,sys.argv[1:]))
