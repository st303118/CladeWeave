"""Quantify added response libraries against the same complete index."""
from quantify import *

def run_red(job):
    index,name=job
    seq=dict(sequences(Path('complete.fa')))
    counts={r['id']:r for r in read(Path('red_counts.tsv'))}
    require(set(seq)==set(counts),'Different sequences')
    with tempfile.TemporaryDirectory(dir='temp') as w:
        w=Path(w)
        n=generate(w,seq,counts,name,792118+index)
        folder=Path('quant')/name
        salmon(['quant','-i','../sim/complete_index','-l','ISF','-1',w/'one.fq','-2',w/'two.fq',
                '--validateMappings','-p','3','-o',folder],Path('quant')/(name+'.log'))
        meta=json.loads((folder/'aux_info/meta_info.json').read_text())
        tab=list(read(folder/'quant.sf'))
        require(meta['num_processed']==n and 0<meta['num_mapped']<=n and meta['library_types']==['ISF'] and not meta['quant_errors'],'Salmon accounting')
        require(len(tab)==len(seq) and {r['Name'] for r in tab}==set(seq),'Unexpected quantification records')
        require(all(len(seq[r['Name']])==int(r['Length']) and float(r['EffectiveLength'])>0 and 0<=float(r['NumReads'])<=n for r in tab),'Ranges')
        total=sum(float(r['NumReads']) for r in tab)
        require(abs(total-meta['num_mapped'])<2,'Estimated total')
        return ['red',name,n,meta['num_mapped'],total,digest(folder/'quant.sf')]

if __name__=='__main__':
    Path('temp').mkdir()
    Path('quant').mkdir()
    libs=[r['library'] for r in read(Path('red_libraries.tsv'))]
    require(len(libs)==len(set(libs))==24,'Library list')
    with concurrent.futures.ProcessPoolExecutor(int(sys.argv[1])) as workers:
        rows=list(workers.map(run_red,enumerate(libs)))
    write_tsv(Path('red_mapping.tsv'),'panel library simulated mapped estimated quant_sha256'.split(),rows)
    for attr in ('EffectiveLength','NumReads'):
        table={name:{r['Name']:r[attr] for r in read(Path('quant')/name/'quant.sf')} for name in libs}
        write_tsv(Path('red.'+attr+'.tsv'),['id']+libs,([k]+[table[name][k] for name in libs] for k in table[libs[0]]))
