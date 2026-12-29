"""Construct opaque coding queries and independent same-genus reference panels."""
from pathlib import Path
import sys,hashlib,json,random
HERE8=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE8.parent/'origin'))
from inputs_public import *
sys.path.insert(0,str(HERE8))
from envrna import sequences,write_tsv
from collections import defaultdict
from search import staging

def coding(root,e):
    # Some assemblies deposit coordinates and a protein accession without a gene ID.
    spans=defaultdict(list)
    for h,s in proteins(source(root,e,'cds')):
        m=re.search(r'\[protein_id=([^\]]+)\]',h)
        loc=re.search(r'\[location=([^\]]+)\]',h)
        if not m or any(x in h for x in ('<','>','[partial','[pseudo','[exception','[transl_except')):continue
        if not re.fullmatch('ATG[ACGT]+',s) or len(s)%3 or not 300<=len(s)<=7500:continue
        aa=tr(s)
        if aa[-1]!='*' or '*' in aa[:-1]:continue
        k=locus(h)
        if not k:
            if not loc or ':' in loc[1]:continue
            chrom=h.split('_cds_')[0].split('|')[-1]
            coords=list(map(int,re.findall('[0-9]+',loc[1])))
            if not coords:continue
            lo,hi=min(coords),max(coords)
            if e['role'] not in ('anchor','strain'):
                if any(a<=hi and lo<=z for a,z in spans[chrom]):continue
                spans[chrom].append((lo,hi))
            k=f"{chrom}:{lo}-{hi}"
        yield k,h.split()[0],m[1],s,aa[:-1]

def prior(holdout=False):
    banned=set()
    for sub in ['origin/results','mixtures/results','transfer/results/all']:
        for r in read(HERE8.parent/sub/'predictions.tsv'):
            for key in ('locus','protein','accession'):
                if r.get(key):banned.add(r[key])
    banned.update(r['competitor'] for r in read(HERE8.parent/'origin/results/competing_pairs.tsv'))
    for e in read(HERE8.parent/'relatives/audit/predictions.tsv'):
        banned.update((e['locus'],e['protein']))
        if e['second']:banned.update(e['second'].split('|')[6:8])
    if holdout:
        for e in read(HERE8/'development/predictions.tsv'):
            banned.update((e['locus'],e['protein']))
            if e['chimera_partner']:banned.update(e['chimera_partner'].split('|')[6:8])
    return banned

def catalog(holdout):
    return HERE8/('heldout.tsv' if holdout else 'sources.tsv')

def assemble(root,out,holdout=False):
    rows=list(read(catalog(holdout)))
    require(len(rows)==len(set(e['sample'] for e in rows))==38,'Independent samples')
    rng=random.Random(8014497 if holdout else 2152027)
    ban=prior(holdout)
    used=set()
    queries=[]
    parts=[]
    for e in rows:
        if e['role'] in ('anchor','strain'):continue
        c=list(coding(root,e))
        print(e['assembly'],len(c),flush=True)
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
        report={'files':{p.name:digest(p) for p in tmp.iterdir()},'sources':digest(catalog(holdout)),
                'cds':{e['assembly']:digest(source(root,e,'cds')) for e in rows}}
        (tmp/'public.json').write_text(json.dumps(report,indent=2,sort_keys=True))


if __name__=='__main__':assemble(*map(Path,sys.argv[1:3]),holdout=sys.argv[3:]==['--heldout'])
