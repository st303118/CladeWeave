"""Extract one complete public transcriptome from the checked MMETSP range."""
import hashlib,sys,zlib,io,tarfile
from pathlib import Path
EXPECTED='9096bc39fa3175c12401a0b053e6a602ce6598cd4d3647216bb91333cf438a36'
MEMBER='MMETSP_assemblies_zenodo/MMETSP0492.trinity_out_2.2.0.Trinity.fasta.renamed.fasta'
def extract(path,out):
    raw=path.read_bytes()
    if len(raw)!=8388608 or hashlib.sha256(raw).hexdigest()!=EXPECTED:raise ValueError('Incorrect MMETSP prefix')
    prefix=zlib.decompressobj(31).decompress(raw)
    with tarfile.open(fileobj=io.BytesIO(prefix),mode='r|') as tar:
        for item in tar:
            if item.name==MEMBER and item.isfile():
                data=tar.extractfile(item).read()
                if len(data)!=22358818 or hashlib.sha256(data).hexdigest()!='3f9b7e80de6b1c898506edc106ebae0351f503dc7b7b08d35ca529db620acc1f':
                    raise ValueError('Incomplete member')
                with out.open('xb') as f:f.write(data)
                return
    raise ValueError('Missing MMETSP member')
if __name__=='__main__':extract(*map(Path,sys.argv[1:]))
