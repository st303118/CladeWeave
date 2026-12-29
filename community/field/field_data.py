"""Build per-library transcript sets from the published MATOU v1.5 occurrence table."""
from bench import *
import zlib, hashlib, math, collections, re
ROOT='https://www.genoscope.cns.fr/tara/localdata/data/Geneset-v1.5/MATOU-v1.5.'
def lines(paths):
    stream=zlib.decompressobj(31)
    tail=b''
    for file in paths:
        with file.open('rb') as f:
            for block in iter(lambda:f.read(262144),b''):
                data=tail+stream.decompress(block)
                chunk,sep,tail=data.rpartition(b'\n')
                if sep:yield chunk
    # Deliberately ignore any partial final line and partial last FASTA record.

def occurrences(paths):
    out=collections.defaultdict(dict)
    last={}
    for chunk in lines(paths):
        head=chunk.split(b'\n',1)[0]
        if head.startswith(b'geneid'):chunk=chunk.split(b'\n',1)[1]
        parts=chunk.rsplit(b'\n',1)[-1].split(b'\t')
        start=chunk.split(b'\n',1)[0].split(b'\t')
        if start[1]==parts[1] and int(start[0])>PLAN['field_end']:
            last[parts[1]]=int(parts[0])
            continue
        for line in chunk.splitlines():
            g,s,v=line.split(b'\t')
            gid=int(g)
            require(gid>last.get(s,0),'Unexpected occurrence order')
            last[s]=gid
            if PLAN['field_start']<=gid<=PLAN['field_end']:
                require(0<float(v)<1,'Unexpected occurrence value')
                out[s.decode()][gid]=v.decode()
    return {s:rows for s,rows in out.items() if last[s.encode()]>PLAN['field_end']}

def prepare_field(inputs,tax,dest):
    parts=[inputs/(x+'.part') for x in PLAN['occurrences']]
    fa=inputs/'fna.part'
    taxa=inputs/'taxonomy.tsv.part'
    meta={p.name:[p.stat().st_size,digest(p)] for p in [*parts,fa,taxa]}
    if (HERE/'downloads.json').exists():require(meta==de.load(HERE/'downloads.json'),'File changed')
    occ=occurrences(parts)
    members=[]
    wanted=set()
    for name in PLAN['samples']:
        ids=sorted(occ[name],key=lambda i:hashlib.sha256(('field-v1/'+name+'/'+str(i)).encode()).digest())
        for k in sorted(ids[:PLAN['field_per_sample']]):
            members.append((name,'t'+str(k),occ[name][k]))
            wanted.add(k)
    print('available',[(s,len(occ[s])) for s in PLAN['samples']],'unique',len(wanted))
    tree=de.Tree(tax)
    data={}
    for block in lines([taxa]):
        for line in block.splitlines():
            if line.startswith(b'geneID'):continue
            g,t,name,rank,_=line.decode().split('\t',4)
            k=int(g)
            if k in wanted:
                require(k not in data,'Two catalog labels')
                data[k]=[t,name,rank,tree.label(int(t)) or '',*[str(tree.ancestor(t,r) or '') for r in ('class','order','phylum')]]
        if int(g)>PLAN['field_end']:break
    require(int(g)>PLAN['field_end'],'Incomplete taxonomic prefix')
    with staging(dest) as tmp:
        write_tsv(tmp/'libraries.tsv',['sample','id','occurrence'],members)
        labels=[]
        observed=set()
        with (tmp/'query.fa').open('w') as f:
            k=None
            for chunk in lines([fa]):
                for line in chunk.splitlines():
                    if line.startswith(b'>'):
                        if k in wanted:
                            s=b''.join(seq).upper()
                            require(k not in observed and re.fullmatch(b'[ACGTRYSWKMBDHVN]+',s),'Invalid catalog sequence')
                            observed.add(k)
                            f.write('>t'+str(k)+'\n'+s.decode()+'\n')
                            labels.append(['t'+str(k),len(s),hashlib.sha256(s).hexdigest(),*data.get(k,['']*7)])
                        k=int(line.split(b'.')[-1])
                        seq=[]
                    else:seq.append(line)
        require(wanted==observed,'Missing FASTA IDs')
        write_tsv(tmp/'labels.tsv',['id','nt','sha256','taxid','name','rank','lineage','class','order','phylum'],labels)
        de.save(tmp/'sample.json',dict(available={s:len(occ[s]) for s in PLAN['samples']},unique=len(wanted),
                products={p.name:digest(p) for p in tmp.iterdir()},downloads=meta,
                taxonomy={p:digest(tax/p) for p in ['nodes.dmp','merged.dmp']}))
if __name__=='__main__':prepare_field(*map(Path,sys.argv[1:]))
