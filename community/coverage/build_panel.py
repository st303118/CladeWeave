"""Add paired CDS and translated proteins to a sequence-verified reference panel."""
from pathlib import Path
import sys, csv, json, argparse
from collections import Counter
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE.parent/'origin'))
from inputs_public import coding, read, source, proteins
from search import staging, require, digest, parse_header
import lineage_de as de

def make(inputs,prior,taxonomy,out,deployment=False):
    tree=de.Tree(taxonomy)
    old=de.load(HERE.parent/'origin/results/panel.json')
    rows=list(read(HERE/'sources.tsv'))
    withheld={int(r['taxid']) for r in rows if r['role']=='holdout'}|{70783}
    banned=withheld|{2486696,2562238}  # all Cladocopium and Effrenium
    if deployment:banned=set()
    require(len({r['assembly'] for r in rows})==len({r['sample'] for r in rows})==len(rows),'Duplicate source')
    require(all(tree.path(t) for t in banned),'Unknown holdout')
    def allow(t):
        path=tree.path(t)
        require(path,'Missing taxon')
        return not banned.intersection(path)
    with staging(out) as tmp:
        stats={}
        classes={}
        drop={}
        checks={}
        for suffix in ['faa','fna']:
            f=prior/('broad.'+suffix)
            checks[f.name]=digest(f)
            require(checks[f.name]==old['outputs'][f.name],'Parent file mismatch')
            seen=set()
            removed=Counter()
            counts=Counter()
            with (tmp/('base.'+suffix)).open('w') as a,(tmp/('broad.'+suffix)).open('w') as b:
                for h,s in proteins(f):
                    if suffix=='faa':key,t=parse_header(h)[:2]
                    else:key,t=h.split()[0],int(h.split('taxid=')[1])
                    if not allow(t):
                        removed[t]+=1
                        continue
                    require(key not in seen,'Repeated parent ID')
                    seen.add(key)
                    counts[str(tree.ancestor(t,'class') or 'unranked')]+=1
                    line='>'+h+'\n'+s+'\n'
                    a.write(line)
                    b.write(line)
                require(len(seen)+sum(removed.values())==old['counts'][suffix+'_broad'],'Parent record count')
                classes['base.'+suffix]=dict(counts)
                additions=Counter()
                for r in rows:
                    if not deployment and r['role']!='add':continue
                    t=int(r['taxid'])
                    require(allow(t) and all(str(tree.ancestor(t,k))==r[k] for k in ['class','order']),'Taxonomy conflict')
                    checks[r['assembly']]=digest(source(inputs,r,'cds'))
                    for locus,ident,acc,nt,aa in coding(inputs,r):
                        if suffix=='faa':
                            kind='ref' if '_' in acc else 'gb'
                            h=kind+'|'+acc+'|'+str(t)+' translated CDS OS='+r['organism']
                            key=parse_header(h)[0]
                            s=aa
                        else:
                            key='envcov_'+acc
                            h=key+' taxid='+str(t)
                            s=nt
                        require(key not in seen,'Duplicate accession '+key)
                        seen.add(key)
                        b.write('>'+h+'\n'+s+'\n')
                        additions[r['assembly']]+=1
                        counts[r['class']]+=1
                    require(additions[r['assembly']]>0,'Empty addition')
                stats[suffix]=dict(additions)
                classes['broad.'+suffix]=dict(counts)
                drop[suffix]=dict(removed)
        require(stats['faa']==stats['fna'],'Mismatched molecule counts')
        de.save(tmp/'panel.json',dict(inputs=checks,added=stats['faa'],classes=classes,excluded=sorted(banned),
            removed=drop,outputs={p.name:digest(p) for p in tmp.iterdir()},sources=digest(HERE/'sources.tsv'),
            nodes=digest(taxonomy/'nodes.dmp'),merged=digest(taxonomy/'merged.dmp')))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('inputs','prior','taxonomy','out'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument("--deployment",action="store_true",help="Include reserved taxa for later samples. Never use this panel for the holdout benchmark.")
    make(**vars(p.parse_args()))
