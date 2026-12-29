"""Build lineage profiles from guarded memberships without rerunning sequence searches."""
import argparse
from pathlib import Path
from collections import Counter
import guarded
from guarded import require,digest,de
from envrna import role,valid_label,RESERVED

def profile(assignments,out,mode='both',target=None):
    require(mode in ('focal','both','exploratory') and
            ((mode=='exploratory' and target is None) or
             (mode!='exploratory' and valid_label(target) and target not in RESERVED)), 'Check target and mode')
    m=de.load(assignments/'run.json')
    require(m.get('policy')==guarded.VERSION and m['source']==digest(Path(guarded.__file__)) and
            m['audit']==digest(assignments/'decisions.tsv'),'Use the matching guarded assignments')
    counts=Counter()
    channels=Counter()
    with de.staging(out) as temp:
        import csv
        with (temp/'recovery_only.tsv').open('w',newline='') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n')
            w.writerow(['id','recovery_only'])
            from itertools import zip_longest
            for r,z in zip_longest(de.table(assignments/'assignments.tsv'),de.labels(assignments,'class','exploratory',None)):
                require(r and z and z[0]==r['id'] and (r['channel']=='primary')==(r['lineage']!='unresolved'),'Profile mismatch')
                channels[r['channel']]+=1
                counts[r['lineage']]+=1
                if r['recovery_only']:w.writerow([r['id'],r['recovery_only']])
        require(dict(channels)==m['channels'],'Channel totals differ')
        for name in (['focal','exploratory'] if mode=='both' else [mode]):
            focal=target if name=='focal' else None
            de.write_tsv(temp/(name+'.tsv'),['lineage','role','transcripts'],
                         ([k,role(k,focal),n] for k,n in sorted(counts.items())))
        de.save(temp/'summary.json',dict(mode=mode,target=target,queries=m['queries'],channels=channels,
                inputs=digest(assignments/'run.json'),outputs={p.name:digest(p) for p in temp.iterdir()}))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['assignments','out']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--mode',choices=['both','focal','exploratory'],default='both')
    p.add_argument('--target')
    profile(**vars(p.parse_args()))
