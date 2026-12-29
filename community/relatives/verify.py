"""Replay the published tabulations without a cluster, reads, or installed R packages."""
import tempfile
from score_relatives import *
from collections import Counter

def extras(comp,added):
    a=list(read(comp/'predictions.tsv'))
    b=list(read(added))
    require(len(a)==len(b)==4880 and all(x['id']==y['id'] for x,y in zip(a,b)),'Wrong follow-up')
    rows=[]
    for name in ['legacy','screened','plus_legacy','plus_screened']:
        for tid in ['267566','267567','267983','267982','2843','216823','all']:
            subset=[(x['species'],(x|y)[name]) for x,y in zip(a,b) if x['region']!='chimera' and tid in ('all',x['species'])]
            n=sum(bool(z) for k,z in subset)
            correct=sum(k==z for k,z in subset)
            rows.append(dict(rule=name,source=tid,n=len(subset),assigned=n,correct=correct,wrong=n-correct,
                             to_dohrnii=sum(z=='267566' for _,z in subset),to_marinoi=sum(z=='267567' for _,z in subset)))
    return rows

def verify(folder):
    audit=folder/'audit'
    results=folder/'results'
    from report import render
    require((folder/'report.html').read_text()==render(folder),'Stale visual report')
    files=json.loads((folder/'checksums.json').read_text())
    for k,h in files.items():
        require(digest(folder/k)==h,'Changed file '+k)
    summary=json.loads((results/'score.json').read_text())
    require(not summary['automatic_species_de'],'Species gate')
    modes=json.loads((audit/'modes.json').read_text())
    for p in ('base','broad'):
        r=[modes[p+'_'+m] for m in ('exploratory','Rhodophyta','stramenopiles')]
        require(r[0]==r[1]==r[2] and r[0]['checked']==4880,'Inconsistent modes')
    panel=json.loads((audit/'panel.audit.json').read_text())
    require(digest(audit/'panel.json')==panel['panel'] and panel['source_taxon_or_exact_overlap']==0,'Panel mismatch')
    require(set(panel['excluded'])=={int(r['species']) for r in read(folder/'sources.tsv') if r['role']!='anchor'},'Unmasked species')
    with tempfile.TemporaryDirectory() as td:
        d=Path(td)/'score'
        run(audit,audit,audit,d)
        save(d/'extra_reference.tsv',extras(audit,audit/'extra_calls.tsv'))
        require({f.name for f in results.iterdir() if not f.name.startswith('.')}=={f.name for f in d.iterdir()},'Missing table')
        for f in d.iterdir():require(digest(f)==digest(results/f.name),f.name)
    print('Verified',len(files),'files and recounted classification, membership, DE calls and BH adjustments.')
if __name__=='__main__':verify(HERE7)
