"""Rebuild the expanded reference and compare two modes. Supply the pinned parent panel and Tara draws."""
import argparse,subprocess,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]

def rebuild(inputs,prior,taxonomy,marine,enriched,out,threads):
    if threads<1:raise ValueError('Threads')
    def run(script,*args):
        subprocess.run([sys.executable,'-B',str(script),*map(str,args)],check=True)
    panel=out/'panel'
    blind=out/'blind'
    out.mkdir(parents=True,exist_ok=False)
    run(HERE/'build_panel.py','--inputs',inputs,'--prior',prior,'--taxonomy',taxonomy,'--out',panel)
    run(HERE/'cohort.py',inputs,taxonomy,marine,enriched,blind)
    queries=[blind/f'query{i}.fa' for i in range(6)]
    run(HERE/'overlap.py',panel,out/'overlap.json',*queries)
    for arm in ['base','broad']:
        run(ROOT/'search.py','index','--proteins',panel/(arm+'.faa'),'--out',out/(arm+'_index'),'--threads',threads)
    for i,q in enumerate(queries):
        work=out/f'search{i}'
        work.mkdir()
        for arm in ['base','broad']:
            run(ROOT/'annotate.py','--mode','both','--target','alveolates','--fasta',q,'--db',out/(arm+'_index'),
                '--nucleotide',panel/(arm+'.fna'),'--nodes',taxonomy/'nodes.dmp','--merged',taxonomy/'merged.dmp',
                '--out',work/arm,'--threads',threads)
        run(ROOT/'origin.py','--fasta',q,'--base',work/'base','--broad',work/'broad','--out',work/'profile')
        run(ROOT/'lineage_de.py','assign','--classification',work,'--taxonomy',taxonomy,'--out',work/'ranks')
        run(HERE/'confirm_modes.py',q,work)
    run(HERE/'study.py',blind,out,taxonomy,out/'collected')
    run(HERE/'fit_study.py',out/'collected/input',out/'study',threads)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for f in 'inputs prior taxonomy marine enriched out'.split():p.add_argument('--'+f,type=Path,required=True)
    p.add_argument('--threads',type=int,default=15)
    rebuild(**vars(p.parse_args()))
