"""Construct opaque coding queries and independent same-genus reference panels."""
from pathlib import Path
import sys,hashlib,json,random
HERE7=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE7.parent/'origin'))
from inputs_public import *
sys.path.insert(0,str(HERE7))
from envrna import sequences,write_tsv
from search import staging

def prior():
    banned=set()
    for sub in ['origin/results','mixtures/results','transfer/results/all']:
        for r in read(HERE7.parent/sub/'predictions.tsv'):
            for key in ('locus','protein','accession'):
                if r.get(key):banned.add(r[key])
    banned.update(r['competitor'] for r in read(HERE7.parent/'origin/results/competing_pairs.tsv'))
    return banned

def assemble(root,out):
    rows=list(read(HERE7/'sources.tsv'))
    require(len(rows)==len(set(e['sample'] for e in rows))==31,'Independent samples')
    rng=random.Random(176412)
    ban=prior()
    used=set()
    queries=[]
    parts=[]
    for e in rows:
        if e['role']=='anchor':continue
        c=list(coding(root,e))
        rng.shuffle(c)
        n=0
        for k,h,a,s,p in c:
            if k in ban or a in ban or not 600<=len(s)<=2200:continue
            if n<160:i,j=0,len(s)
            else:
                size=3*rng.randint(80,190) if n<240 else 360
                i=3*rng.randint(1,(len(s)-size-3)//3)
                j=i+size
            u=s[i:j]
            if u in used or rc(u) in used:continue
            used.add(u)
            ban.update((k,a))
            d=[e['assembly'],e['taxid'],e['species'],e['genus'],e['lineage'],e['role'],k,a,i,j]
            if n<240:queries.append((d+['intact' if n<160 else 'partial',''],u))
            else:parts.append((d,u))
            n+=1
            if n==248:break
        require(n==248,e['assembly'])
    rng.shuffle(parts)
    parts.sort(key=lambda x:x[0][3])
    for (d,u),(v,w) in zip(parts[:80],parts[80:]):
        require(d[3]!=v[3],'Chimera pair')
        queries.append((d+['chimera','|'.join(map(str,v))],u+w))
    rng.shuffle(queries)
    fields='id assembly taxid species genus lineage role locus protein start end region second strand length_nt'.split()
    truth=[]
    with staging(out) as tmp:
        with (tmp/'query.fa').open('w') as f,(tmp/'mask.tsv').open('w') as m,(tmp/'pool.fa').open('w') as pool:
            for d,u in queries:
                q='q%024x'%rng.getrandbits(96)
                strand=rng.choice('+-')
                seq=u if strand=='+' else rc(u)
                truth.append([q]+d+[strand,len(seq)])
                for seg in ([u[:360],u[360:]] if d[-1] else [u]):
                    m.write(q+'\t'+tr(seg).rstrip('*')+'\n')
                f.write('>'+q+'\n'+seq+'\n')
                if not d[-1]:pool.write('>'+q+'\n'+seq+'\n')
        write_tsv(tmp/'truth.tsv',fields,truth)
        report={'files':{p.name:digest(p) for p in tmp.iterdir()},'sources':digest(HERE7/'sources.tsv'),
                'cds':{e['assembly']:digest(source(root,e,'cds')) for e in rows}}
        (tmp/'public.json').write_text(json.dumps(report,indent=2,sort_keys=True))

def anchors(root,out,remove):
    meta=[]
    with staging(out) as tmp:
        with (tmp/'reference.fa').open('w') as f:
            for e in read(HERE7/'sources.tsv'):
                if e['role']!='anchor' or e['species']==remove:continue
                meta.append([e[k] for k in ['species','genus','lineage','sample','assembly']])
                for j,(_,_,_,s,_) in enumerate(coding(root,e)):
                    f.write('>r{}_{} taxid={}\n{}\n'.format(e['species'],j,e['species'],s))
        write_tsv(tmp/'species.tsv','taxid genus lineage biosample assembly'.split(),meta)

if __name__=='__main__':
    if len(sys.argv)==3:assemble(*map(Path,sys.argv[1:]))
    else:anchors(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])
