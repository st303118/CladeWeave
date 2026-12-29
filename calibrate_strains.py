"""Fit and apply a species eligibility table for a specific pair of reference panels."""
import argparse,csv,json
from pathlib import Path
from itertools import zip_longest
from collections import Counter
from envrna import write_tsv
from search import require,staging,digest
from strain_support import read_table,compatible

RULES={'first':'checked_first','screened':'checked_multi'}
POSITIVES=20
NEGATIVES=200

def read_run(first,second,result):
    report=json.loads((result/'comparison.json').read_text())
    require(report['output']==digest(result/'strain_candidates.tsv') and report['code']==digest(Path(__file__).with_name('strain_support.py')),'Results or classifier changed')
    docs=[]
    identity={'classifier':report['code'],'gate':digest(Path(__file__))}
    for kind,folder in [('first',first),('second',second)]:
        f=folder/'evidence.json'
        require(digest(f)==report[kind],'Incorrect marker file')
        e=json.loads(f.read_text())
        docs.append(e)
        identity[kind]={k:e['inputs'][k] for k in ['reference','metadata']}
    compatible(*docs)
    require(docs[0]['inputs']['query']==docs[1]['inputs']['query'],'Mixed query sets')
    return identity,docs[0]['species'],docs[0]['inputs']['query']

def assess(species,truth,rows):
    counts={m:{t:Counter() for t in species} for m in RULES}
    seen=set()
    for y in rows:
        k=y['id']
        require(k not in seen and k in truth,'Duplicate or missing calibration ID')
        seen.add(k)
        r=truth[k]
        require(r['species'] and r['genus'] and r['region'],'Incomplete calibration labels')
        for arm in RULES:
            called=y[arm]
            require(not called or called in species,'Off-panel species')
            for t,ref in species.items():
                c=counts[arm][t]
                target=r['species']==t and r['region']!='chimera'
                absent=r['species'] not in species and r['region']!='chimera' and r['genus']==ref['genus']
                c['positive']+=int(target)
                c['negative']+=int(absent)
                c['correct']+=int(called==t and target)
                c['wrong']+=int(called==t and not target)
    require(seen and seen==set(truth),'Unpaired calibration set')
    for arm in RULES:
        for c in counts[arm].values():
            c['eligible']=bool(c['correct']>=POSITIVES and c['negative']>=NEGATIVES and c['wrong']==0)
    return counts

def shared_ids(training,holdout):
    from envrna import sequences
    from specificity import reverse
    import hashlib
    def key(s):
        return hashlib.sha256(min(s,reverse(s)).encode()).digest()
    new={key(s) for _,s in sequences(holdout)}
    return {q for q,s in sequences(training) if key(s) in new}

def train(first,second,result,truth,out,calibration_fasta=None,holdout_fasta=None):
    identity,species,queries=read_run(first,second,result)
    labels={}
    for r in read_table(truth):
        require(r['id'] not in labels,'Repeated truth ID')
        labels[r['id']]=r
    require(bool(calibration_fasta)==bool(holdout_fasta),'Supply both FASTAs for overlap checking')
    skip=set()
    if calibration_fasta:
        require(digest(calibration_fasta)==queries,'Calibration FASTA mismatch')
        skip=shared_ids(calibration_fasta,holdout_fasta)
        require(skip.issubset(labels),'Unknown exclusion')
        for k in skip:del labels[k]
    counts=assess(species,labels,(r for r in read_table(result/'strain_candidates.tsv') if r['id'] not in skip))
    doc=dict(excluded_training_ids=sorted(skip),binding=identity,calibration_query=queries,counts=counts,truth=digest(truth),
             tested=digest(result/'comparison.json'),minimum_correct=POSITIVES,minimum_absent_congeners=NEGATIVES)
    with staging(out) as temp:
        (temp/'policy.json').write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')
        write_tsv(temp/'calibration.tsv','rule species positive negative correct wrong eligible'.split(),
            ([m,t,c['positive'],c['negative'],c['correct'],c['wrong'],int(c['eligible'])] for m in RULES for t,c in sorted(counts[m].items())))

def filter_calls(r,policy):
    values=[]
    for method in RULES:
        raw=r[method]
        if raw:require(r['channel']=='primary' and not r['recovery_only'] and r['expanded']!='unresolved','Ineligible input')
        c=policy['counts'][method].get(raw,{})
        passed=c.get('eligible') is True and c['correct']>=POSITIVES and c['negative']>=NEGATIVES and c['wrong']==0
        values.append(raw if passed else '')
    return values

def apply(first,second,result,policy,out):
    identity,species,queries=read_run(first,second,result)
    doc=json.loads(policy.read_text())
    require(doc['binding']==identity and queries!=doc['calibration_query'],'Reference mismatch or reused calibration query')
    counts=Counter()
    def stream():
        for r in read_table(result/'strain_candidates.tsv'):
            base,dual=filter_calls(r,doc)
            status='eligible_candidate' if dual else 'withheld_by_calibration' if r['screened'] else 'no_candidate'
            counts[status]+=1
            yield [r['id'],r['expanded'],r['channel'],r['recovery_only'],base,dual,status]
    with staging(out) as d:
        write_tsv(d/'assignments.tsv','id lineage channel recovery_only checked_first checked_multi decision'.split(),stream())
        log=dict(counts=dict(counts),automatic_species_de=False,policy=digest(policy),input=digest(result/'comparison.json'),
                 output=digest(d/'assignments.tsv'))
        (d/'run.json').write_text(json.dumps(log,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(required=True)
    for func,arg in [(train,'truth'),(apply,'policy')]:
        p=sub.add_parser(func.__name__)
        for field in ['first','second','result',arg,'out']:p.add_argument(field,type=Path)
        if func==train:
            p.add_argument('--calibration-fasta',type=Path)
            p.add_argument('--holdout-fasta',type=Path)
        p.set_defaults(func=func)
    params=vars(parser.parse_args())
    params.pop('func')(**params)
