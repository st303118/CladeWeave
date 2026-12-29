"""Simulate noisy paired reads using the previous library generator on all templates."""
from data import *
from stress import salmon
from strain_reads import task
import concurrent.futures

def run(workers,holdout=False):
    Path('temp').mkdir()
    salmon(['index','-t','pool.fa','-i','index','-k','25','-p','4','--keepDuplicates'],Path('index.log'))
    with concurrent.futures.ProcessPoolExecutor(workers) as pool:
        rows=list(pool.map(task,range(1,55),[572354 if holdout else 847811]*54))
    write_tsv(Path('mapping.tsv'),'library simulated mapped estimated quant_sha256'.split(),rows)
    for field in ('NumReads','EffectiveLength'):
        mat={r[0]:{a['Name']:a[field] for a in read(Path(r[0])/'quant.sf')} for r in rows}
        write_tsv(Path(field+'.tsv'),['id']+list(mat),([k]+[mat[col][k] for col in mat] for k in mat['s1']))

if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2:]==['--heldout'])
