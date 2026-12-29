"""Extract the first 5,000 complete unigenes from a MATOU v1.5 byte-range response."""
from pathlib import Path
import hashlib,sys,zlib
part=Path(sys.argv[1]).read_bytes()
if hashlib.sha256(part).hexdigest()!='62e6296214dcb77aaa2aaa1a8fb6b17f6fa375b87e79736ab08cd8921b320cc5':
    raise ValueError('MATOU prefix changed')
s=zlib.decompressobj(31).decompress(part)
chunks=s.split(b'>')
if chunks[0] or len(chunks)<5002 or not chunks[5000].endswith(b'\n'):
    raise ValueError('Incomplete FASTA')
with Path(sys.argv[2]).open('xb') as out:
    out.write(b'>'.join(chunks[:5001]))
