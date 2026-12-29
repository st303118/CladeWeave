"""Generate paired fragments with substitutions, then quantify each library twice."""
from inputs_public import *
from envrna import sequences,write_tsv
import json,random,tempfile,subprocess,concurrent.futures,os
from statistics import median
from collections import Counter
from math import isfinite

def salmon(args,log):
    with log.open('x') as f:subprocess.run(['salmon']+list(map(str,args)),stdout=f,stderr=f,check=True)

def generate(p,seq,counts,name,seed):
    r=random.Random(seed)
    def noisy(s):
        changes=int(r.expovariate(0.00300451))
        if changes>=100:return s
        x=list(s)
        while changes<100:
            x[changes]=r.choice('ACGT'.replace(x[changes],''))
            changes+=1+int(r.expovariate(0.00300451))
        return ''.join(x)
    serial=0
    keys=list(seq)
    draws=[k for k in keys for _ in range(int(counts[k][name]))]
    r.shuffle(draws)
    with (p/'one.fq').open('x') as a,(p/'two.fq').open('x') as b:
        for key in draws:
            s=seq[key]
            n=r.randint(210,320)
            start=r.randrange(len(s)-n+1)
            serial+=1
            for stream,read in [(a,s[start:start+100]),(b,rc(s[start+n-100:start+n]))]:
                stream.write('@r'+str(serial)+'\n'+noisy(read)+'\n+\n'+'I'*100+'\n')
    return serial

def run(job):
    number,name=job
    seq=dict(sequences(Path('complete.fa')))
    counts={c['id']:c for c in read(Path('truth_counts.tsv'))}
    require(set(seq)==set(counts),'Simulation input set')
    rows=[]
    with tempfile.TemporaryDirectory(dir='temp') as w:
        w=Path(w)
        n=generate(w,seq,counts,name,596113+number)
        for arm in ('complete','initial'):
            folder=Path(arm)/name
            salmon(['quant','-i',arm+'_index','-l','ISF','-1',w/'one.fq','-2',w/'two.fq','--validateMappings','-p','3','-o',folder],Path(arm)/(name+'.log'))
            meta=json.loads((folder/'aux_info/meta_info.json').read_text())
            quant=list(read(folder/'quant.sf'))
            expect=dict(sequences(Path(arm+'.fa')))
            require(n==meta['num_processed'] and 0<meta['num_mapped']<=n and meta['library_types']==['ISF'],'Mapping accounting')
            require(len(quant)==len(expect) and {q['Name'] for q in quant}==set(expect),'Index sequence set')
            require(all(int(q['Length'])==len(expect[q['Name']]) and float(q['EffectiveLength'])>0 and
                        0<=float(q['NumReads'])<=n for q in quant),'Quantification range')
            total=sum(float(q['NumReads']) for q in quant)
            require(abs(total-meta['num_mapped'])<2,'Fragment sum')
            rows.append([arm,name,n,meta['num_mapped'],total,digest(folder/'quant.sf')])
    return rows

def main(workers):
    Path('temp').mkdir()
    for arm in ('complete','initial'):
        Path(arm).mkdir()
        salmon(['index','-t',arm+'.fa','-i',arm+'_index','-p','4','-k','25','--keepDuplicates'],Path(arm+'.log'))
    libs=[r['library'] for r in read(Path('libraries.tsv'))]
    require(len(set(libs))==len(libs)==72,'Library manifest')
    with concurrent.futures.ProcessPoolExecutor(workers) as pool:
        jobs=list(pool.map(run,enumerate(libs)))
    write_tsv(Path('mapping.tsv'),'panel library simulated mapped estimated quant_sha256'.split(),[r for pair in jobs for r in pair])
    for arm in ('complete','initial'):
        for attr in ('EffectiveLength','NumReads'):
            table={name:{x['Name']:x[attr] for x in read(Path(arm)/name/'quant.sf')} for name in libs}
            write_tsv(Path(arm+'.'+attr+'.tsv'),['id']+libs,([k]+[table[name][k] for name in libs] for k in table[libs[0]]))
if __name__=='__main__':main(int(sys.argv[1]))
