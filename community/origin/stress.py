"""Post-validation stress test of a missing congener in the 7,000 fragment pool."""
from quantify import *

def prepare(blind,results,out):
    from search import staging
    m=json.loads((results/'validation.json').read_text())
    require(digest(results/'predictions.tsv')==m['outputs']['predictions.tsv'],'Predictions changed')
    seq=dict(sequences(blind/'query.fa'))
    truth={r['id']:r for r in read(blind/'truth.tsv')}
    rows=[r for r in read(results/'predictions.tsv') if r['sample'] in ('common','rare','absent')]
    require(len(rows)==len(set(r['id'] for r in rows))==7000,'Pooled mixture')
    require(all(r['taxid']==truth[r['id']]['taxid'] and len(seq[r['id']])==int(r['length_nt'])>=200 for r in rows),'Fragment mismatch')
    require(all(r['primary']=='unresolved' and not r['species_taxid'] for r in rows if r['channel']=='recovery_only'),'Recovery')
    with staging(out) as d:
        with (d/'pool.fa').open('w') as f:
            for r in rows:f.write('>'+r['id']+'\n'+seq[r['id']]+'\n')
        fields='id taxid group primary species_taxid channel'.split()
        write_tsv(d/'labels.tsv',fields,([r[k] for k in fields] for r in rows))

def task(j):
    col='s'+str(j)
    counts={r['id']:int(r[col]) for r in read(Path('planted.tsv'))}
    seq=dict(sequences(Path('pool.fa')))
    require(set(seq)==set(counts),'Quantification templates')
    rng=random.Random(436797+j)
    draws=[k for k in seq for _ in range(counts[k])]
    rng.shuffle(draws)
    def read_end(s):
        require(len(s)==75,'Read length')
        pos=int(rng.expovariate(.00300451))
        while pos<75:
            s=s[:pos]+rng.choice('ACGT'.replace(s[pos],''))+s[pos+1:]
            pos+=1+int(rng.expovariate(.00300451))
        return s
    with tempfile.TemporaryDirectory(dir='temp') as temp:
        p=Path(temp)
        with (p/'left.fq').open('x') as a,(p/'right.fq').open('x') as b:
            for m,k in enumerate(draws):
                seq0=seq[k]
                size=rng.randint(155,195)
                i=rng.randrange(len(seq0)-size+1)
                frag=seq0[i:i+size]
                if rng.randrange(2):frag=rc(frag)
                for stream,s in [(a,frag[:75]),(b,rc(frag[-75:]))]:
                    stream.write('@m'+str(m)+'\n'+read_end(s)+'\n+\n'+'I'*75+'\n')
        salmon(['quant','-i','index','-l','IU','-1',p/'left.fq','-2',p/'right.fq','-p','3','--validateMappings','-o',col],Path(col+'.log'))
        folder=Path(col)
        meta=json.loads((folder/'aux_info/meta_info.json').read_text())
        quant=list(read(folder/'quant.sf'))
        require(meta['num_processed']==len(draws) and 0<meta['num_mapped']<=len(draws) and meta['library_types']==['IU'] and not meta['quant_errors'],'Fragment accounting')
        require({r['Name'] for r in quant}==set(seq) and len(quant)==len(seq),'Index changed')
        require(all(int(r['Length'])==len(seq[r['Name']]) and float(r['EffectiveLength'])>0 and 0<=float(r['NumReads'])<=len(draws) for r in quant),'Quantification range')
        total=sum(float(r['NumReads']) for r in quant)
        require(abs(total-meta['num_mapped'])<5,'Estimated counts')
        return [col,len(draws),meta['num_mapped'],total,digest(folder/'quant.sf')]

def simulate(workers):
    Path('temp').mkdir()
    salmon(['index','-t','pool.fa','-i','index','-k','25','-p','4','--keepDuplicates'],Path('index.log'))
    with concurrent.futures.ProcessPoolExecutor(workers) as pool:
        rows=list(pool.map(task,range(1,19)))
    write_tsv(Path('mapping.tsv'),'library simulated mapped estimated quant_sha256'.split(),rows)
    for field in ('NumReads','EffectiveLength'):
        mat={r[0]:{a['Name']:a[field] for a in read(Path(r[0])/'quant.sf')} for r in rows}
        write_tsv(Path(field+'.tsv'),['id']+list(mat),([k]+[mat[col][k] for col in mat] for k in mat['s1']))
if __name__=='__main__':
    if len(sys.argv)==2:simulate(int(sys.argv[1]))
    else:prepare(*map(Path,sys.argv[1:]))
