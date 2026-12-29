"""Paired reads from the fresh strain mixture with a 0.4% substitution probability."""
from quantify import *

def task(j,seed=847811):
    col='s'+str(j)
    counts={r['id']:int(r[col]) for r in read(Path('planted.tsv'))}
    seq=dict(sequences(Path('pool.fa')))
    require(set(seq)==set(counts),'Quantification templates')
    rng=random.Random(seed+j)
    draws=[k for k in seq for _ in range(counts[k])]
    rng.shuffle(draws)
    def read_end(s):
        require(len(s)==75,'Read length')
        pos=int(rng.expovariate(.00400802))
        while pos<75:
            s=s[:pos]+rng.choice('ACGT'.replace(s[pos],''))+s[pos+1:]
            pos+=1+int(rng.expovariate(.00400802))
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

