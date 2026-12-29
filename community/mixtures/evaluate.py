"""Validate provenance and mode equivalence, then score untouched public mixtures."""
from make import read
from records import *
from score import catalogs
from sensitive import verified
import transfer
from envrna import write_tsv,role
from search import staging
from itertools import zip_longest
from collections import Counter,defaultdict
from fractions import Fraction
import json,math

UNKNOWN='unresolved'
PLAN=HERE/'protocol.json'
ARMS=['original','primary','recovery_only']


def read_gz(p):
    with gzip.open(p,'rt') as f:yield from csv.DictReader(f,delimiter='\t')


def validate(blind,audit,root,target):
    meta=json.loads((root/'panel/panel.json').read_text())
    extra=json.loads((root/'panel.audit.json').read_text())
    qa=json.loads(audit.read_text())
    require(extra['panel']==digest(root/'panel/panel.json') and extra['source_taxon_or_exact_overlap']==0
            and qa['inputs']==meta['queries'] and qa['unique_oriented_mixture_sequences']==7000,'Audit mismatch')
    for name,h in qa['inputs'].items():require(digest(blind/name)==h,'Query changed')
    x,a=verified(root/'base')
    y,b=verified(root/'broad')
    transfer.check_pair(a,b)
    for name,run in [('base',a),('broad',b)]:
        require(run['mode']=='both' and run['target']==target and run['search']['transcripts']==14400
                and run['input_sha256']['fasta']==qa['inputs']['query.fa'] and
                run['db']['source_sha256']==meta['outputs'][name+'.faa'] and
                run['nt_search']['reference']==meta['outputs'][name+'.fna'],'Wrong taxonomy run')
    pair=json.loads((root/'pair/transfer.json').read_text())
    review=json.loads((root/'review/review.json').read_text())
    require(x==pair['original'] and y==pair['expanded'] and pair['rule_sha256']==digest(Path(transfer.__file__))
            and review['comparison']==digest(root/'pair/transfer.json'),'Rule binding')
    for d,manifest in [('pair',pair),('review',review)]:
        for name,h in manifest['files'].items():require(digest(root/d/name)==h,'File changed '+name)
    labels={r['id']:r for r in read(blind/'truth.tsv')}
    extra_rows=list(read_gz(root/'review/recovery_only.tsv.gz'))
    recovery={r['transcript_id']:r for r in extra_rows}
    require(len(extra_rows)==len(recovery),'Repeated recovery')
    rows=[]
    counts=Counter()
    inside=zip_longest(catalogs(root/'base',target),catalogs(root/'broad',target),
                       read_gz(root/'review/catalog.tsv.gz'),transfer.paired(root/'base',root/'broad'))
    for prev,expanded,r,ev in inside:
        require(prev and expanded and r and ev,'Missing row')
        k=r['transcript_id']
        t=labels.pop(k)
        require(k==prev['transcript_id']==expanded['transcript_id']==ev[0]['transcript_id'] and
                int(expanded['length_nt'])==int(t['end'])-int(t['start']),'Sequence order/length')
        require(transfer.decide(*ev)==(r['paired_lineage'],r['paired_channel'],r['paired_reason']),'Decision mismatch')
        c,g=r['channel'],r['lineage']
        primary=expanded['lineage']
        require(r['primary_lineage']==primary and prev['lineage']==prev['call:combined'] and
                primary==expanded['call:combined'] and expanded['info:tier']==r['expanded_tier'],'Channel mismatch')
        if primary!=UNKNOWN:require(c=='primary' and g==primary and k not in recovery,'Primary overlap')
        elif r['paired_channel']=='recovered':
            require(c=='recovery_only' and g==r['paired_lineage']!=UNKNOWN and recovery.pop(k)==r,'Recovery error')
        else:require(c=='unresolved' and g==UNKNOWN and k not in recovery,'Invalid call')
        counts[c,g]+=1
        rows.append(dict(**t,original=prev['lineage'],primary=primary,recovery_only=(g if c=='recovery_only' else UNKNOWN),
                         tier=expanded['info:tier'],evidence=expanded['info:decision'],channel=c,paired_reason=r['paired_reason'],
                         protein_match_taxid=expanded['info:best_taxid'],nucleotide_match_taxid=expanded['info:nt_taxid']))
    require(not labels and not recovery and len(rows)==14400,'Incomplete matrix')
    for mode in ['focal','exploratory']:
        obs=Counter()
        for r in read(root/'review'/(mode+'.tsv')):
            require(r['role']==role(r['lineage'],target if mode=='focal' else None),'Mode role')
            obs[r['channel'],r['lineage']]+=int(r['transcripts'])
        require(obs==counts,'Mode totals')
    return rows


def pct(x,y):
    return round(x*100/y,4) if y else ''


def stats(rows,arm):
    calls=[r for r in rows if r[arm]!=UNKNOWN]
    truth=sum(r['group']!='outside' for r in rows)
    right=sum(r[arm]==r['group'] for r in calls)
    return [len(rows),truth,len(calls),right,len(calls)-right,len(rows)-len(calls),pct(right,truth),pct(right,len(calls))]


def focal(rows,arm,label):
    truth=sum(r['group']==label for r in rows)
    assigned=sum(r[arm]==label for r in rows)
    correct=sum(r['group']==label==r[arm] for r in rows)
    return [truth,assigned,correct,assigned-correct,pct(correct,truth),pct(correct,assigned)]


def gate(rows,plan):
    target=plan['target']
    limits=plan['thresholds']
    def ratio(t):
        return Fraction(t[3],t[2]) if t[2] else 0
    old,primary=[stats(rows,arm) for arm in ARMS[:2]]
    tests={'pooled_precision':ratio(primary)>=Fraction(str(limits['overall_precision'])),
           'precision_preserved':ratio(primary)>=ratio(old),'recall_preserved':primary[3]>=old[3]}
    for key in plan['mix_n']:
        sub=[r for r in rows if r['sample']==key]
        n,calls,correct,wrong,*_=focal(sub,'primary',target)
        require(len(sub)==plan['mix_n'][key] and n==plan['focal_n'][key],'Bad mixture')
        if key=='absent':tests['no_absent_false_calls']=wrong<=limits['absent_target_false_calls']
        else:tests[key+'_precision']=bool(calls and Fraction(correct,calls)>=Fraction(str(limits[key+'_target_precision'])))
        if key=='rare':tests['rare_support']=calls>=limits['minimum_rare_calls']
    return tests


def evaluate(blind,audit,root,out):
    plan=json.loads(PLAN.read_text())
    rows=validate(blind,audit,root,plan['target'])
    main=[r for r in rows if r['sample'] in plan['mix_n']]
    names={r['taxid']:r['organism'] for r in read(HERE/'sources.tsv')}
    by=defaultdict(list)
    matched=defaultdict(dict)
    for r in rows:
        s=r['sample']
        if s=='field':continue
        if s in plan['paired']:
            by['controls',s].append(r)
            matched[r['taxid'],r['locus']][s]=r
        else:
            n=int(r['end'])-int(r['start'])
            for k in [('mixture',s),('pooled','all'),('group',r['group']),('species',names[r['taxid']]),
                      ('region',r['region']),('length','<300' if n<300 else '300-599' if n<600 else '600-999' if n<1000 else '1000+'),
                      ('strand',r['strand'])]:
                by[k].append(r)
            if r['group']!='outside':by['pooled','mapped'].append(r)
    require(len(matched)==600 and all(set(a)==set(plan['paired']) for a in matched.values()),'Missing matched controls')
    counts=Counter()
    for (tid,k),block in matched.items():
        for arm in ARMS:
            def state(r):return 'abstained' if r[arm]==UNKNOWN else 'correct' if r[arm]==r['group'] else 'incorrect'
            for other in ('mRNA','junction','UTR'):
                counts[arm,other,state(block['CDS']),state(block[other])]+=1
    groups=sorted({r['group'] for r in main if r['group']!='outside'})
    tests=gate(main,plan)
    field=Counter((r['channel'],r['primary'] if r['channel']=='primary' else r['recovery_only']) for r in rows if r['sample']=='field')
    confusion=Counter((r['sample'],arm,r['group'],r[arm]) for r in main for arm in ARMS)
    tests['no_recovery_overlap']=not any(r['primary']!=UNKNOWN and r['recovery_only']!=UNKNOWN for r in rows)
    tests['mode_agreement']=True
    with staging(out) as d:
        write_tsv(d/'metrics.tsv','axis stratum method queries mapped_truth called correct incorrect not_called recall_pct precision_pct'.split(),
            ([*key,arm,*stats(block,arm)] for key,block in sorted(by.items()) for arm in ARMS))
        write_tsv(d/'focal.tsv','axis stratum method lineage true_n called correct false_positive recall_pct precision_pct'.split(),
            ([*key,arm,g,*focal(block,arm,g)] for key,block in sorted(by.items()) if key[0] in ('pooled','mixture','controls','region')
             for arm in ARMS for g in groups))
        write_tsv(d/'predictions.tsv',list(rows[0]),[list(r.values()) for r in rows])
        write_tsv(d/'recovery_only.tsv',list(rows[0]),[list(r.values()) for r in rows if r['channel']=='recovery_only'])
        write_tsv(d/'confusion.tsv','mixture method source prediction count'.split(),[(*k,v) for k,v in sorted(confusion.items())])
        write_tsv(d/'paired.tsv','method alternative CDS_result alternative_result loci'.split(),[(*k,v) for k,v in sorted(counts.items())])
        write_tsv(d/'field.tsv','channel assignment queries'.split(),[(*k,v) for k,v in sorted(field.items())])
        sub=[]
        for tid,n in names.items():
            species=[r for r in main if r['taxid']==tid]
            sub.append([tid,n,species[0]['group'],len(species),*(sum(r[arm]=='Rhodophyta' for r in species) for arm in ARMS)])
        write_tsv(d/'target_sources.tsv','taxid source group n original primary recovery_only'.split(),sub)
        rec=dict(queries=len(rows),mixtures=len(main),loci=7600,checks=tests,protocol=digest(PLAN),source=digest(Path(__file__)),
                 inputs=dict(panel=digest(root/'panel/panel.json'),source_audit=digest(audit),panel_audit=digest(root/'panel.audit.json'),
                             primary=digest(root/'broad/run.json'),original=digest(root/'base/run.json'),review=digest(root/'review/review.json')),
                 outputs={p.name:digest(p) for p in d.iterdir()})
        (d/'validation.json').write_text(json.dumps(rec,sort_keys=True,indent=2)+'\n')
        print(tests)

if __name__=='__main__':evaluate(*map(Path,sys.argv[1:]))
