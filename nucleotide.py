"""Competitive local nucleotide alignments with explicit unmatched queries."""
import argparse
import gzip
import json
from itertools import groupby
from pathlib import Path
import re
import subprocess
import shutil

from envrna import digest, sequences, read_text, DNA
from search import require, staging, proteins

OPTIONS = '-c --paf-no-hit -k 13 -w 6 -m 35 -s 50 -p 0.65 -N 100 -I 4G -K 25M'.split()
FILES = ['queries.tsv.gz', 'reference.tsv.gz', 'alignments.paf.gz', 'mapper.log']


def records(path):
    """Yield PAF rows for each query. IDs and lengths must match the complete query map."""
    with read_text(path/'queries.tsv.gz') as queries,read_text(path/'alignments.paf.gz') as hits:
        stream=groupby((s.rstrip('\n').split('\t') for s in hits),lambda row:row[0])
        for n,line in enumerate(queries,1):
            uid,ident,size=line.rstrip('\n').split('\t')
            key,rows=next(stream,(None,()))
            require(uid==key==f'Q{n}','Missing or out-of-order nucleotide query '+ident)
            block=list(rows)
            require(all(len(r)>=12 and r[1]==size for r in block),'Invalid PAF record')
            if any(r[4]=='*' or r[5]=='*' for r in block):
                require(len(block)==1 and block[0][2:12]==['0','0','*','*','0','0','0','0','0','0'],
                        'Conflicting or invalid unmapped record')
                block=[]
            yield ident,int(size),block
        require(next(stream,None) is None,'Unexpected nucleotide queries')


def verified(path,query_sha,ref_sha):
    meta=json.loads((path/'receipt.json').read_text())
    require(meta['schema']=='nt-v1' and meta['options']==OPTIONS and
            meta['fasta']==query_sha and meta['reference']==ref_sha,'Incompatible nucleotide search')
    for name in FILES:
        require(digest(path/name)==meta['outputs'][name],'Nucleotide artifact changed: '+name)
    return meta


def search(fasta,reference,out,threads=4,program='minimap2'):
    exe=shutil.which(str(program))
    require(exe and threads>=1,'Need minimap2 and a positive thread count')
    exe=str(Path(exe).resolve())
    meta=dict(schema='nt-v1',options=OPTIONS,threads=threads,fasta=digest(fasta),
              reference=digest(reference),engine=digest(Path(__file__)),
              version=subprocess.check_output([exe,'--version'],text=True).strip())
    with staging(out) as work:
        refs=set()
        total=0
        with (work/'reference.fa').open('w') as fa,gzip.open(work/'reference.tsv.gz','wt') as names:
            for i,(header,seq) in enumerate(proteins(reference),1):
                ident=header.split()[0]
                ids=re.findall(r'(?:^|\s)taxid=([1-9][0-9]*)(?=\s|$)',header)
                require(len(ids)==1 and ident not in refs and DNA.fullmatch(seq),'Invalid nucleotide reference: '+header[:100])
                refs.add(ident)
                total+=len(seq)
                require(total<=3_900_000_000,'Reference exceeds single-index size limit')
                fa.write(f'>N{i}\n{seq.replace("U","T")}\n')
                names.write(f'N{i}\t{ident}\t{ids[0]}\t{len(seq)}\n')
        meta.update(sequences=len(refs),bases=total)
        del refs
        seen=set()
        with (work/'query.fa').open('w') as fa,gzip.open(work/'queries.tsv.gz','wt') as names:
            for i,(key,s) in enumerate(sequences(fasta),1):
                require(key not in seen,'Duplicate '+key)
                seen.add(key)
                fa.write(f'>Q{i}\n{s.replace("U","T")}\n')
                names.write(f'Q{i}\t{key}\t{len(s)}\n')
        meta.update(queries=len(seen))
        del seen
        with (work/'mapper.log').open('w') as log, (work/'alignments.paf').open('wb') as f:
            result=subprocess.run([exe,*OPTIONS,'-t',str(threads),'reference.fa','query.fa'],
                                  cwd=work,stdout=f,stderr=log)
        require(result.returncode==0,(work/'mapper.log').read_text()[-600:])
        with (work/'alignments.paf').open('rb') as src,gzip.open(work/'alignments.paf.gz','wb',compresslevel=2) as dst:
            shutil.copyfileobj(src,dst)
        count=matched=0
        for _,_,hits in records(work):
            count+=1
            matched+=bool(hits)
        require(count==meta['queries'] and digest(fasta)==meta['fasta'] and
                digest(reference)==meta['reference'],'Query accounting or input change')
        for name in ('reference.fa','query.fa','alignments.paf'):
            (work/name).unlink()
        meta.update(matched=matched,outputs={name:digest(work/name) for name in FILES})
        (work/'receipt.json').write_text(json.dumps(meta,indent=2))
    return meta


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('fasta','reference','out'):
        parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--program',default='minimap2')
    print(json.dumps(search(**vars(parser.parse_args()))))
