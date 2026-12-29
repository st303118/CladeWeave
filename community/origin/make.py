"""Assemble blinded public mixtures with real transcript lengths and matched regional controls."""
from inputs_public import *
import hashlib
from collections import Counter
from envrna import sequences, write_tsv
from search import staging
import random,json
SEED=790317
M='3f9b7e80de6b1c898506edc106ebae0351f503dc7b7b08d35ca529db620acc1f'
def previous():
    return {(r['taxid'],r['locus']) for path in ('transfer/results/all','mixtures/results')
            for r in read(HERE.parent/path/'predictions.tsv') if r['taxid']}
def draw(root,mmetsp,out):
    require(digest(mmetsp)==M,'Unexpected empirical assembly')
    lengths=[len(s) for k,s in sequences(mmetsp)]
    require(len(lengths)==27492 and min(lengths)>=150,'Assembly length profile')
    banned=previous()
    rng=random.Random(SEED)
    src=list(read(HERE/'sources.tsv'))
    pool=[]
    hashes={}
    seen=set()
    def key():return hashlib.sha256(str(rng.getrandbits(128)).encode()).hexdigest()[:22]
    for e in src:
        t=e['taxid']
        for kind in ('rna','cds'):
            p=source(root,e,kind)
            hashes[str(p.relative_to(root))]=digest(p)
        data=view(root,e)
        order=sorted(k for k in data if (t,k) not in banned)
        rng.shuffle(order)
        def add(k,sample,x,y,drawn):
            name,acc,s,lo,hi=data[k]
            strand='-' if sample!='expression' and rng.randrange(2) else '+'
            q=s[x:y]
            cds=max(0,min(y,hi)-max(x,lo))
            if strand=='-':q=rc(q)
            region=('UTR_only' if not cds else 'intact_CDS_with_UTR' if cds==hi-lo and len(q)>cds else
                    'intact_CDS' if cds==hi-lo else 'partial_with_UTR' if cds<len(q) else 'partial_CDS')
            l=max(x,lo)
            l+=(-(l-lo))%3
            h=min(y,hi-3)
            h-=(h-lo)%3
            pep=tr(s[l:h]) if h>l else ''
            pool.append((key(),sample,t,e['assembly'],k,name,acc,e['group'],strand,len(s),lo,hi,x,y,cds,region,drawn,q,pep))
        todo=[z for z in ('common','rare','absent') for _ in range(int(e[z]))]
        rng.shuffle(todo)
        want=int(e['paired'])
        used=set()
        for k in order:
            if not want:break
            _,_,s,lo,hi=data[k]
            if max(lo,len(s)-hi)<180 or s in seen:continue
            u=lo-180 if lo>=180 and (len(s)-hi<180 or rng.randrange(2)) else hi
            junction=hi if u==hi else lo
            for a,x,y in [('mRNA',0,len(s)),('CDS',lo,hi),('UTR',u,u+180),('junction',junction-90,junction+90)]:
                add(k,a,x,y,y-x)
            seen.add(s)
            used.add(k)
            want-=1
        count=int(e['expression'])
        for k in order:
            if not count:break
            _,_,s,lo,hi=data[k]
            if k in used or not 700<=len(s)<=2200 or s in seen or rc(s) in seen:continue
            add(k,'expression',0,len(s),len(s))
            seen.add(s)
            used.add(k)
            count-=1
        require(count==0,'Insufficient simulation templates')
        for k in order:
            if not todo:break
            if k in used:continue
            _,_,s,lo,hi=data[k]
            if s in seen:continue
            drawn=rng.choice(lengths)
            n=min(drawn,len(s))
            x=rng.randrange(len(s)-n+1)
            add(k,todo.pop(),x,x+n,drawn)
            seen.add(s)
        require(not todo and want==0,'Insufficient examples in '+e['organism'])
        print(e['organism'],len(pool),flush=True)
    require(len(pool)==10180==len({r[0] for r in pool}),'Mixture size')
    rng.shuffle(pool)
    with staging(out) as d:
        write_tsv(d/'truth.tsv','id sample taxid assembly locus rna protein group strand transcript_length cds_start cds_end start end coding_bases region drawn_length'.split(),[r[:-2] for r in pool])
        with (d/'query.fa').open('w') as f,(d/'mask.tsv').open('w') as a:
            for r in pool:
                f.write('>'+r[0]+'\n'+r[-2]+'\n')
                if len(r[-1])>=30:a.write(r[0]+'\t'+r[-1]+'\n')
        meta=dict(seed=SEED,sources=hashes,length_profile=M,counts=Counter(r[1] for r in pool),
                  files={p.name:digest(p) for p in d.iterdir()})
        (d/'public.json').write_text(json.dumps(meta,indent=2,sort_keys=True))
        print(meta['counts'])
if __name__=='__main__':draw(*map(Path,sys.argv[1:]))
