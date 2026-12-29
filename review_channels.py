"""Keep the expanded primary calls, isolate non-overlapping recovery and record disagreements."""
import argparse
from collections import Counter
import csv
import gzip
from itertools import zip_longest
import json
from pathlib import Path

from envrna import role,write_tsv
from search import require,digest,staging
import transfer


def channel(broad,paired,source):
    if broad!=transfer.UNKNOWN:
        return 'primary',broad
    if source=='recovered':
        require(paired!=transfer.UNKNOWN,'Recovery has no label')
        return 'recovery_only',paired
    return 'unresolved',transfer.UNKNOWN


def export(base,broad,comparison,out):
    hx,x=transfer.verified(base)
    hy,y=transfer.verified(broad)
    transfer.check_pair(x,y)
    rec=json.loads((comparison/'transfer.json').read_text())
    require(rec['original']==hx and rec['expanded']==hy and rec['rule_sha256']==digest(Path(transfer.__file__))
            and rec['mode']==x['mode'] and rec['target']==x['target'],'Wrong comparison')
    for name,h in rec['files'].items():
        require(Path(name).name==name and digest(comparison/name)==h,'Changed comparison output')
    counts=Counter()
    cols='transcript_id length_nt channel lineage primary_lineage expanded_tier paired_lineage paired_channel paired_reason'.split()
    with staging(out) as stage:
        with gzip.open(comparison/'decisions.tsv.gz','rt') as src, \
             gzip.open(stage/'catalog.tsv.gz','wt',newline='') as dst, \
             gzip.open(stage/'recovery_only.tsv.gz','wt',newline='') as extra:
            allrows=csv.writer(dst,delimiter='\t',lineterminator='\n')
            added=csv.writer(extra,delimiter='\t',lineterminator='\n')
            allrows.writerow(cols)
            added.writerow(cols)
            for pair,r in zip_longest(transfer.paired(base,broad),csv.DictReader(src,delimiter='\t')):
                require(pair and r,'Incomplete comparison')
                a,b=pair
                require(a['transcript_id']==r['transcript_id'] and a['length_nt']==r['length_nt'] and
                        transfer.decide(a,b)==(r['lineage'],r['channel'],r['reason']) and
                        b['call:combined']==r['expanded_profile'],'Different decision or query')
                cat,g=channel(b['call:combined'],r['lineage'],r['channel'])
                row=[r['transcript_id'],r['length_nt'],cat,g,b['call:combined'],b['info:tier'],
                     r['lineage'],r['channel'],r['reason']]
                counts[cat,g]+=1
                allrows.writerow(row)
                if cat=='recovery_only':added.writerow(row)
        require(sum(counts.values())==rec['queries']==y['search']['transcripts'],'Query count changed')
        for mode in x['manifests']:
            focus=x['target'] if mode=='focal' else None
            write_tsv(stage/(mode+'.tsv'),['channel','lineage','role','transcripts'],
                      ((*k,role(k[1],focus),n) for k,n in sorted(counts.items())))
        report=dict(comparison=digest(comparison/'transfer.json'),source=digest(Path(__file__)),
                    mode=x['mode'],target=x['target'],queries=rec['queries'],
                    files={p.name:digest(p) for p in stage.iterdir()})
        (stage/'review.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('base','broad','comparison','out'):p.add_argument('--'+name,type=Path,required=True)
    export(**vars(p.parse_args()))
