"""Download only the named public GenBank and RefSeq files and verify the provider's checksums."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv, hashlib, subprocess, sys

PLAN=Path(__file__).with_name("sources.tsv")

def fetch(item):
    root,entry=item
    url=entry["url"].rstrip("/")
    name=url.rsplit("/",1)[-1]
    if not url.startswith("https://ftp.ncbi.nlm.nih.gov/genomes/all/") or not name.startswith(entry["assembly"]+"_"):
        raise ValueError(url)
    def download(remote,local):
        if not local.exists():
            tmp=local.with_suffix(local.suffix+".part")
            subprocess.run(["curl","-fsSL","--connect-timeout","10","--max-time","100","--retry","1",url+"/"+remote,"-o",str(tmp)],check=True)
            tmp.rename(local)
    directory=root/entry["assembly"]
    directory.mkdir(parents=True,exist_ok=True)
    manifest=directory/"md5checksums.txt"
    download(manifest.name,manifest)
    for kind in ['cds_from_genomic.fna']+(['protein.faa'] if entry['use']=='reference' else []):
        filename=name+"_"+kind+".gz"
        dest=directory/(kind+".gz")
        expected=[line.split()[0] for line in manifest.read_text().splitlines() if line.endswith(' ./'+filename)]
        if len(expected)!=1: raise ValueError(filename)
        download(filename,dest)
        if hashlib.md5(dest.read_bytes()).hexdigest()!=expected[0]: raise ValueError("Checksum mismatch for "+filename)
        print(entry['assembly'],kind,dest.stat().st_size,flush=True)

def checked(item):
    try:fetch(item)
    except Exception as e:
        print('ERROR',item[1]['assembly'],e,flush=True)
        return 1
    return 0
if __name__=="__main__":
    with PLAN.open() as f, ThreadPoolExecutor(3) as pool:
        sys.exit(int(any(list(pool.map(checked,((Path(sys.argv[1]),r) for r in csv.DictReader(f,delimiter="\t")))))))
