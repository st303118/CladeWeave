"""Quantify two independent mixtures, each against its entire template collection."""
from draw import *
from strain_reads import task, salmon
import concurrent.futures
def run(trial,n):
    require(trial in (1,2) and n>=1,'Trial or workers')
    Path('temp').mkdir()
    salmon(['index','-t','pool.fa','-i','index','-k','25','-p','4','--keepDuplicates'],Path('index.log'))
    with concurrent.futures.ProcessPoolExecutor(n) as ex:
        rows=list(ex.map(task,range(1,31),[843152+trial*100]*30))
    write_tsv(Path('mapping.tsv'),'library simulated mapped estimated quant_sha256'.split(),rows)
    for field in ('NumReads','EffectiveLength'):
        mat={r[0]:{a['Name']:a[field] for a in read(Path(r[0])/'quant.sf')} for r in rows}
        write_tsv(Path(field+'.tsv'),['id']+list(mat),([k]+[mat[col][k] for col in mat] for k in mat['s1']))
if __name__=='__main__':run(*map(int,sys.argv[1:]))
