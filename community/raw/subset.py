"""Download the start of each ENA mate and retain complete paired records for a workflow test."""
from pathlib import Path
import csv,hashlib,subprocess,gzip,re,sys,concurrent.futures,tempfile,json

def check(cond,msg):
    if not cond:raise ValueError(msg)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def make(row,d,n):
    run=row['sample']
    check(re.fullmatch('[DES]RR[0-9]+',run),'Invalid read accession')
    item=dict(run=run,pairs=n)
    with tempfile.TemporaryDirectory(dir=d) as tmp:
        t=Path(tmp)
        first=[]
        for mate in (1,2):
            key='R'+str(mate)
            url=row[key]
            check(url.startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/') and url.endswith('/'+run+'/'+run+'_'+str(mate)+'.fastq.gz'),'Unexpected mate URL')
            p=t/'prefix'
            h=t/'headers'
            length=int(row[key+'_bytes'])
            size=min(length,3145728)
            subprocess.run(['curl','--proto','=https','-fsS','--retry','2','--connect-timeout','10','--max-time','105','--range',f'0-{size-1}','--max-filesize',str(size),'-D',h,'-o',p,url],timeout=340,check=True)
            check(p.stat().st_size==size and ('content-range: bytes 0-%s/%s'%(size-1,length)) in h.read_text().lower(),'Incomplete or changed range')
            name=run+'_'+key+'.fq.gz'
            out=t/name
            with gzip.open(p,'rb') as src, out.open('xb') as dest,gzip.GzipFile(filename='',mode='wb',fileobj=dest,mtime=0,compresslevel=3) as w:
                raw=hashlib.sha256()
                for i in range(n):
                    a,b,c,e=[src.readline() for _ in range(4)]
                    check(a.startswith(b'@'+run.encode()+b'.') and c.startswith(b'+') and e.endswith(b'\n') and len(b)==len(e)>1,'Bad record or short range')
                    k=re.sub(b'/[12]$',b'',a.split()[0])
                    if mate==1:first.append(k)
                    else:check(first[i]==k,'Different spot order')
                    rec=a+b+c+e
                    raw.update(rec)
                    w.write(rec)
            item[key]=dict(prefix_bytes=size,prefix_sha256=sha(p),records_sha256=raw.hexdigest(),file_sha256=sha(out))
        check(len(set(first))==n,'Repeated identifiers')
        for p in t.glob('*.fq.gz'):p.rename(d/p.name)
    return item
def build(manifest,d,n,workers):
    with manifest.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
    check(n>0 and len(set(r['sample'] for r in rows))==len(rows)>0 and 1<=workers<=6,'Invalid subset request')
    d.mkdir()
    with concurrent.futures.ThreadPoolExecutor(workers) as ex:
        result=list(ex.map(lambda r:make(r,d,n),rows))
    with (d/'samples.tsv').open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['sample','condition','unit','R1','R2'])
        for r in rows:
            k=r['sample']
            w.writerow([k,r['condition'],r['unit'],k+'_R1.fq.gz',k+'_R2.fq.gz'])
    (d/'subset.json').write_text(json.dumps(dict(manifest=sha(manifest),records=result),indent=2)+'\n')
if __name__=='__main__':build(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
