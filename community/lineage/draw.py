"""Select non-overlapping coding loci from public assemblies for two mixed samples."""
from pathlib import Path
import random,sys,csv,re,json,collections
HERE9=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE9.parent/'strains'))
from data import read,prior,coding,write_tsv,rc,digest,staging,require,tr
from search import parse_header
S=HERE9.parents[1]
def sources():
    meta=list(read(HERE9/'sources.tsv'))
    require(len(meta)==len({r['assembly'] for r in meta})==50,'Assembly overlap')
    samples=[r['sample'] for r in meta if r['sample']]
    require(len(samples)==len(set(samples)),'Known sample overlap')
    return meta

def banned():
    ids=prior(True)
    for r in read(HERE9.parent/'strains/validation/predictions.tsv'):
        ids.update([r['locus'],r['protein']])
        if r['chimera_partner']:ids.update(r['chimera_partner'].split('|')[6:8])
    return ids

def draw(root,dest):
    ban=banned()
    seen=set()
    rng=random.Random(17213812)
    out=[]
    for e in sources():
        if e['role']!='query':continue
        seq=list(coding(root,e))
        rng.shuffle(seq)
        n=0
        for k,_,p,s,_ in seq:
            if not 630<=len(s)<=2400 or k in ban or p in ban:continue
            trial=n%2+1
            part=n>=160
            size=rng.randint(95,192)*3 if part else len(s)
            i=3*rng.randint(1,(len(s)-size-3)//3) if part else 0
            x=s[i:i+size]
            canon=min(x,rc(x))
            if canon in seen:continue
            seen.add(canon)
            ban.update([p,k])
            strand=rng.choice('+-')
            q='l%024x'%rng.getrandbits(96)
            out.append(([q,trial,e['assembly'],e['taxid'],k,p,i,i+size,strand,'partial' if part else 'intact',e['genus'],e['family'],e['class']],x if strand=='+' else rc(x)))
            n+=1
            if n==240:break
        print(e['organism'],len(seq),n,flush=True)
        require(n==240,'Insufficient new loci '+e['assembly'])
    rng.shuffle(out)
    require(len(seen)==len(out)==5760,'Draw size')
    with staging(dest) as tmp:
        fields='id trial assembly taxid locus protein start end strand region genus family class'.split()
        for trial in [None,1,2]:
            d=tmp if trial is None else tmp/str(trial)
            if trial:d.mkdir()
            rows=[(r,s) for r,s in out if trial is None or r[1]==trial]
            write_tsv(d/'truth.tsv',fields,(x for x,_ in rows))
            with (d/('pool.fa' if trial else 'query.fa')).open('w') as f:
                for row,seq in rows:f.write('>'+row[0]+'\n'+seq+'\n')
        (tmp/'draw.json').write_text(json.dumps({str(f.relative_to(tmp)):digest(f) for f in tmp.rglob('*') if f.is_file()},indent=2,sort_keys=True))

def references(root,dest):
    seen=set()
    with staging(dest) as tmp:
        stats={}
        with (tmp/'broad.faa').open('w') as proteins,(tmp/'broad.fna').open('w') as nt:
            for e in sources():
                if e['role']=='query':continue
                n=0
                for _,_,p,s,pep in coding(root,dict(e,role='anchor')):
                    if p in seen:continue
                    kind='gb' if re.fullmatch(r'[A-Z]{3}[0-9]{5,}\.\d+',p) else 'ref'
                    h=kind+'|'+p+'|'+e['taxid']+' translated CDS OS='+e['organism']
                    parse_header(h)
                    proteins.write('>'+h+'\n'+pep+'\n')
                    nt.write('>'+p+' taxid='+e['taxid']+'\n'+s+'\n')
                    seen.add(p)
                    n+=1
                print(e['organism'],n,flush=True)
                require(n>=500,e['assembly'])
                stats[e['assembly']]=n
                if e['role']=='base':prefix=len(seen)
        for ext in ['faa','fna']:
            with (tmp/('broad.'+ext)).open() as f,(tmp/('base.'+ext)).open('w') as w:
                for _ in range(prefix):w.write(next(f)+next(f))
        info=dict(assemblies=stats,base=prefix,broad=len(seen),outputs={f.name:digest(f) for f in tmp.iterdir()})
        (tmp/'panel.json').write_text(json.dumps(info,sort_keys=True,indent=2))
if __name__=='__main__':
    {'draw':draw,'references':references}[sys.argv[1]](*map(Path,sys.argv[2:]))
