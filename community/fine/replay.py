"""Regenerate the independent classification evidence from the public sequences and pinned inputs."""
from panel import *
import argparse,subprocess,os
import prepare,confirm_modes,rank_evidence,panel_check,fine_rank

def run(panel,draw,taxonomy,work,threads):
    require(threads>0,'Thread count')
    w=work.resolve()
    w.mkdir()
    q=[draw/f'q{i}.fa' for i in range(4)]
    (w/'panel').symlink_to(panel.resolve(),target_is_directory=True)
    for arm in ['base','far','near']:
        subprocess.run([sys.executable,'-B',S/'search.py','index','--proteins',panel/(arm+'.faa'),
                        '--out',w/(arm+'_index'),'--threads',str(threads)],check=True)
        if arm!='base':panel_check.compare(panel/'base',panel/arm,w/('check_'+arm),q)
    for i,query in enumerate(q):
        d=w/f'search{i}'
        d.mkdir()
        for arm in ['base','near','far']:
            subprocess.run([sys.executable,'-B',S/'annotate.py','--mode','both','--target','green_plants',
                '--fasta',query,'--db',w/(arm+'_index'),'--nucleotide',panel/(arm+'.fna'),'--nodes',taxonomy/'nodes.dmp',
                '--merged',taxonomy/'merged.dmp','--threads',str(threads),'--out',d/arm],check=True)
        confirm_modes.check(query,d)
        for arm in ['far','near']:
            z=d/(arm+'pair')
            z.mkdir()
            (z/'base').symlink_to('../base',target_is_directory=True)
            (z/'broad').symlink_to('../'+arm,target_is_directory=True)
            subprocess.run([sys.executable,'-B',S/'origin.py','--fasta',query,'--base',z/'base','--broad',z/'broad','--out',z/'profile'],check=True)
            # Each stage runs in a separate process so taxonomy caches can be reclaimed.
            for cmd in [
                [S/'lineage_de.py','assign','--classification',z,'--taxonomy',taxonomy,'--out',z/'ranks'],
                [S/'rank_evidence.py','--classification',z,'--taxonomy',taxonomy,'--assignments',z/'ranks','--out',z/'split'],
                [S/'fine_rank.py','--classification',z,'--taxonomy',taxonomy,'--assignments',z/'ranks','--split',z/'split',
                 '--certificate',w/('check_'+arm)/'nested.json','--out',z/'fine']]:
                subprocess.run([sys.executable,'-B',*cmd],check=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['panel','draw','taxonomy','work']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--threads',type=int,default=12)
    run(**vars(p.parse_args()))
