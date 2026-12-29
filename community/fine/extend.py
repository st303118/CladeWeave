"""Extend the unmasked panel for new samples. Never score the benchmark against these files."""
from panel import *
import shutil

def build(old,inputs,out):
    parent=old/'panel.json'
    require(digest(parent)=='a9dec031b64ad70589b66388f735b5dc57af70b8b8e99b03a038cdfe9b8a18c0','Wrong deployment parent')
    m=de.load(parent)
    sources=list(read(HERE/'sources.tsv'))
    require(len(sources)==6 and len({r['taxid'] for r in sources})==6,'Wrong source panel')
    inputs_sha={r['assembly']:digest(source(inputs,r,'cds')) for r in sources}
    with staging(out) as dest:
        additions={}
        for ext in ['faa','fna']:
            a='base.'+ext
            b='broad.'+ext
            for name in [a,b]:
                require(digest(old/name)==m['outputs'][name],'Parent mismatch')
                shutil.copyfile(old/name,dest/name)
                require(digest(dest/name)==m['outputs'][name],'Copy mismatch')
            seen=set()
            counts=collections.Counter()
            sorokiniana=0
            for h,s in proteins(dest/b):
                k,t=parse_header(h)[:2] if ext=='faa' else (h.split()[0],int(h.split('taxid=')[1]))
                require(k not in seen,'Duplicate parent')
                seen.add(k)
                sorokiniana+=int(t==3076)
            require(sorokiniana>=9900,'Expected existing Chlorella sorokiniana panel')
            with (dest/b).open('a') as f:
                for r in sources:
                    if r['taxid']=='3076':continue
                    for loc,ident,acc,seq,aa in coding(inputs,r):
                        if ext=='faa':
                            h=('ref' if '_' in acc else 'gb')+'|'+acc+'|'+r['taxid']+' translated CDS OS='+r['organism']
                            key=parse_header(h)[0]
                        else:
                            key='fine_'+acc
                            h=key+' taxid='+r['taxid']
                        require(key not in seen,'Overlapping source accession '+key)
                        seen.add(key)
                        f.write('>'+h+'\n'+(aa if ext=='faa' else seq)+'\n')
                        counts[r['assembly']]+=1
            additions[ext]=counts
        require(additions['faa']==additions['fna'] and len(additions['faa'])==5,'Inconsistent additions')
        de.save(dest/'panel.json',dict(parent=digest(parent),added=additions['faa'],inputs=inputs_sha,existing_taxon=3076,
              sources=digest(HERE/'sources.tsv'),outputs={f.name:digest(f) for f in dest.iterdir()}))
if __name__=='__main__':build(*map(Path,sys.argv[1:]))
