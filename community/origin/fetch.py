from pathlib import Path
import csv,hashlib,sys,concurrent.futures,subprocess,os
def get(entry):
 root,info=entry
 d=root/info['assembly']
 d.mkdir(exist_ok=True,parents=True)
 url=info['url'].rstrip('/')
 name=url.split('/')[-1]
 if not url.startswith('https://ftp.ncbi.nlm.nih.gov/genomes/all/') or not name.startswith(info['assembly']+'_'):raise ValueError(url)
 def download(p,remote):
    if not p.exists():
        part=Path(str(p)+'.part')
        subprocess.run(['curl','-fsSL','--connect-timeout','8','--max-time','95','--retry','1',url+'/'+remote,'-o',str(part)],check=True)
        part.rename(p)
 m=d/'md5checksums.txt'
 download(m,m.name)
 for kind in (['cds'] if info['group']=='decoy' else ['rna','cds']):
    local=kind+'_from_genomic.fna.gz'
    remote=name+'_'+local
    md5=[s.split()[0] for s in m.read_text().splitlines() if s.endswith(' ./'+remote)]
    if len(md5)!=1:raise ValueError(remote)
    file=d/local
    download(file,remote)
    if hashlib.md5(file.read_bytes()).hexdigest()!=md5[0]:raise ValueError(file)
 print(info['assembly'],info['organism'],flush=True)
if __name__=='__main__':
 with open(sys.argv[1]) as f,concurrent.futures.ThreadPoolExecutor(3) as e:
    list(e.map(get,[(Path(sys.argv[2]),r) for r in csv.DictReader(f,delimiter='\t')]))
