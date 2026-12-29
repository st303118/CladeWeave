"""Check paired library direction against independently oriented, sense-coded CDS."""
from pathlib import Path
import argparse,subprocess,tempfile,sys
from collections import Counter
import itertools,json
from read_qc import pairs
from search import digest,require,staging

def verdict(fr,rf):
    if fr+rf<100:return 'insufficient'
    p=fr/(fr+rf)
    if p>=.90:return 'FR'
    if p<=.10:return 'RF'
    if .35<=p<=.65:return 'U'
    return 'ambiguous'

def inspect(name,r1,r2,reference,threads=2,limit=20000):
    with tempfile.TemporaryDirectory() as root:
        work=Path(root)
        paths=[work/'one.fq',work/'two.fq']
        n=0
        with paths[0].open('wb') as a,paths[1].open('wb') as b:
            for _,rows in itertools.islice(pairs(r1,r2),limit):
                n+=1
                for f,r in zip((a,b),rows):f.write(b'@p%d\n'%n+r[2]+b'\n+\n'+r[3]+b'\n')
        mates=[]
        for path in paths:
            dest=path.with_suffix('.paf')
            with dest.open('wb') as w:
                subprocess.run(['minimap2','-x','sr','-t',str(threads),'--secondary=no',reference,path],stdout=w,check=True)
            seen={}
            with dest.open() as f:
                for line in f:
                    r=line.split()
                    if int(r[11])<20 or int(r[10])<60 or int(r[9])<.95*int(r[10]):continue
                    k=r[0]
                    seen[k]=None if k in seen else (r[5],r[4])
            mates.append(seen)
        count=Counter()
        for k,u in mates[0].items():
            v=mates[1].get(k)
            if u and v and u[0]==v[0]:
                if (u[1],v[1])==('+','-'):count['FR']+=1
                elif (u[1],v[1])==('-','+'):count['RF']+=1
        return dict(sample=name,sampled=n,FR=count['FR'],RF=count['RF'],direction=verdict(count['FR'],count['RF']),
                    r1_sha256=digest(r1),r2_sha256=digest(r2))
def run(sheet,reference,out,threads):
    import csv
    with sheet.open() as h:rows=list(csv.DictReader(h,delimiter='\t'))
    h=digest(reference)
    with staging(out) as dest:
        data=[inspect(r['sample'],sheet.parent/r['R1'],sheet.parent/r['R2'],reference,threads) for r in rows]
        require(digest(reference)==h and len(set(r['sample'] for r in data))==len(rows)>0,'Check inputs')
        record=dict(reference=h,unit='independent CDS pair',data=data)
        (dest/'orientation.json').write_text(json.dumps(record,indent=2)+'\n')
        for r in data:print(r['sample'],r['FR'],r['RF'],r['direction'])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['sheet','reference','out']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--threads',type=int,default=2)
    run(**vars(p.parse_args()))
