"""Compare paired reference searches. Keep rescue calls in their own catalog."""
import argparse
import csv
import gzip
import json
from collections import Counter
from itertools import zip_longest
from pathlib import Path

from envrna import role, write_tsv, RESERVED
from confidence import TIERS
from search import require, digest, staging
from sensitive import recovery, verified, UPPER

UNKNOWN = 'unresolved'
VERSION = '0.5.0-dev'


def candidate(r):
    base=r['call:combined']
    tier=r['info:tier']
    label=r['info:candidate']
    require(tier in TIERS and (tier=='unresolved')==(not label) and label not in RESERVED
            and base==(label if tier in UPPER else UNKNOWN), 'Invalid input tier')
    reason=recovery(r)
    return (label if reason else base),reason


def conflict(r,g):
    return (r['info:decision'] not in {'insufficient_evidence','limited_single_source','both_strong',
                                        'concordant','nucleotide_only','protein_only'}
            or r['info:reason'] not in ('consistent_group','short_or_low_coverage','no_match')
            or r['info:nt_state'] not in ('consistent_group','limited_alignment','no_alignment')
            or any(r['info:'+key] not in ('',g) for key in ('near_groups','nt_group_window','candidate'))
            or any(r['info:'+key] not in (g,'no_hit',UNKNOWN) for key in ('nt_call','protein_call')))


def strong(r,g):
    if r['info:protein_call']!=g or r['info:near_groups']!=g or r['info:reason']!='consistent_group':
        return False
    aa=int(r['info:aligned_aa'])
    p,q,s,e=(float(r['info:'+k]) for k in ('pident','query_coverage','protein_coverage','evalue'))
    require(0<=p<=100 and 0<q<=1 and 0<s<=1 and 0<=e<=1e-5 and aa>0,'Alignment out of range')
    if aa>=100:
        return p>=50 and q>=.65 and s>=.50 and e<=1e-20
    return 40<=aa<=60 and p>=70 and q>=.8 and e<=1e-14


def decide(a,b):
    """Return lineage, channel and reason. A change of group never transfers."""
    old,rule=candidate(a)
    new,_=candidate(b)
    if new==UNKNOWN:
        return UNKNOWN,'abstain','not_supported_in_expanded'
    if old not in (UNKNOWN,new) or conflict(a,new) or conflict(b,new):
        return UNKNOWN,'abstain','competitor'
    if old==new and not rule:
        return old,'original',a['info:tier']
    if any(r['info:compartment_keyword'] not in ('','0') for r in (a,b)):
        return UNKNOWN,'abstain','compartment_warning'
    if old==new:
        return old,'recovered',rule
    # The earlier panel can support the same group below its reporting
    # threshold. Require the expanded run to pass a reporting rule itself.
    if a['info:candidate']==new and a['info:decision']=='limited_single_source':
        return new,'recovered','consistent_candidate'
    if strong(b,new):
        return new,'recovered','expanded_alignment'
    return UNKNOWN,'abstain','limited_new_evidence'


def check_pair(x,y):
    require(x['mode']==y['mode'] and x['target']==y['target'],'Modes or targets differ')
    keys=lambda m:{k:v for k,v in m['input_sha256'].items() if k!='nucleotide'}
    require('nt_search' in x and 'nt_search' in y and keys(x)==keys(y) and
            x['group_definitions']==y['group_definitions'] and
            x['db']['source_sha256']!=y['db']['source_sha256'] and
            x['nt_search']['reference']!=y['nt_search']['reference'],'Incompatible paired runs')
    for m in (x,y):
        require(m['nt_search']['reference']==m['input_sha256']['nucleotide'] and
                m['search']['fasta_sha256']==m['input_sha256']['fasta'] and
                m['search']['reference_sha256']==m['db']['source_sha256'],'Search binding')


def paired(left,right):
    with gzip.open(left/'evidence.tsv.gz','rt') as x,gzip.open(right/'evidence.tsv.gz','rt') as y:
        a=csv.DictReader(x,delimiter='\t')
        b=csv.DictReader(y,delimiter='\t')
        require(a.fieldnames==b.fieldnames and a.fieldnames[:3]==['transcript_id','length_nt','call:combined']
                and len(set(a.fieldnames))==len(a.fieldnames),'Mismatched columns')
        seen=set()
        for p,q in zip_longest(a,b):
            require(p and q and None not in p and None not in q and None not in p.values() and None not in q.values()
                    and p['transcript_id']==q['transcript_id'] and p['length_nt']==q['length_nt']
                    and p['transcript_id'] and p['transcript_id'] not in seen,'Unpaired or repeated transcript')
            seen.add(p['transcript_id'])
            yield p,q


def run(base,broad,out):
    hx,x=verified(base)
    hy,y=verified(broad)
    check_pair(x,y)
    counts=Counter()
    head='transcript_id length_nt original_tier original_profile original_recovery expanded_profile expanded_recovery lineage channel reason'.split()
    with staging(out) as dest:
        with gzip.open(dest/'decisions.tsv.gz','wt',newline='') as allrows, \
             gzip.open(dest/'recovered.tsv.gz','wt',newline='') as added:
            writer=csv.writer(allrows,delimiter='\t',lineterminator='\n')
            review=csv.writer(added,delimiter='\t',lineterminator='\n')
            writer.writerow(head)
            fields='best_accession best_taxid aligned_aa pident query_coverage protein_coverage evalue'.split()
            review.writerow(head+['expanded_'+k for k in fields])
            for a,b in paired(base,broad):
                g,ch,r=decide(a,b)
                row=[a['transcript_id'],a['length_nt'],a['info:tier'],a['call:combined'],candidate(a)[1],
                     b['call:combined'],candidate(b)[1],g,ch,r]
                writer.writerow(row)
                if ch=='recovered':review.writerow(row+[b['info:'+k] for k in fields])
                counts[ch,g]+=1
        require(sum(counts.values())==x['search']['transcripts']==y['search']['transcripts'],'Missing query')
        for mode in x['manifests']:
            target=x['target'] if mode=='focal' else None
            write_tsv(dest/(mode+'.tsv'),['channel','lineage','role','transcripts'],
                      ((*k,role(k[1],target),n) for k,n in sorted(counts.items())))
        require(hx==digest(base/'run.json') and hy==digest(broad/'run.json'),'Source changed')
        record=dict(version=VERSION,mode=x['mode'],target=x['target'],original=hx,expanded=hy,
                    rule_sha256=digest(Path(__file__)),queries=sum(counts.values()),
                    files={p.name:digest(p) for p in dest.iterdir()})
        (dest/'transfer.json').write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('base','broad','out'):parser.add_argument('--'+key,type=Path,required=True)
    run(**vars(parser.parse_args()))
