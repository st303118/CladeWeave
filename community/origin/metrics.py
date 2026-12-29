"""Validate provenance and mode equivalence, then score untouched public mixtures."""
from inputs_public import *
import gzip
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
        require(run['mode']=='both' and run['target']==target and run['search']['transcripts']==10180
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
    require(not labels and not recovery and len(rows)==10180,'Incomplete matrix')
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


def evaluate(blind,audit,root,profile,out):
    import origin
    plan=json.loads(PLAN.read_text())
    rows=validate(blind,audit,root,plan['target'])
    meta=json.loads((profile/'origin.json').read_text())
    require(meta['inputs']['broad']==digest(root/'broad/run.json') and meta['inputs']['base']==digest(root/'base/run.json')
            and meta['code']==digest(Path(origin.__file__)) and meta['inputs']['fasta']==digest(blind/'query.fa'),'Origin manifest mismatch')
    for name,v in meta['outputs'].items():require(digest(profile/name)==v,'Profile changed')
    calls={r['transcript_id']:r for r in read(profile/'catalog.tsv')}
    recovered={r['transcript_id']:r for r in read(profile/'recovery_only.tsv')}
    for r in rows:
        c=calls.pop(r['id'])
        require(c['expanded']==r['primary'] and c['original']==r['original'] and
                (c['recovery_only'] or UNKNOWN)==r['recovery_only'],'Primary or recovery changed')
        if c['recovery_only']:require(recovered.pop(r['id'])==c and c['primary']==UNKNOWN and not c['species_taxid'],'Recovery overlap')
        if c['channel']=='coding':
            require(c['expanded']==UNKNOWN and c['primary']!=UNKNOWN and c['orf_frame'],'Coding overlap')
        else:require(c['expanded']==c['primary'],'Primary changed')
        r.update({k:v for k,v in c.items() if k not in ('transcript_id','original','recovery_only')})
        r['coding_only']=r['primary'] if r['channel']=='coding' else UNKNOWN
    require(not calls and not recovered,'Extra calls')
    for mode in ('exploratory','focal'):
        expected=Counter((r['channel'],r['primary'],role(r['primary'],plan['target'] if mode=='focal' else None)) for r in rows)
        actual={(a['channel'],a['lineage'],a['role']):int(a['transcripts']) for a in read(profile/(mode+'.tsv'))}
        require(expected==actual,'Different mode results')
    main=[r for r in rows if r['sample'] in plan['mix_n']]
    checks=gate(main,plan)
    checks.update(mode_agreement=True,no_recovery_overlap=True)
    parts={('pool','all'):main}
    for field in ('sample','region','group','taxid'):
        for row in (rows if field=='sample' else main):
            parts.setdefault((field,row[field]),[]).append(row)
    arm_names=['original','expanded','primary','coding_only','recovery_only']
    metrics=[]
    focal_rows=[]
    for (field,val),subset in parts.items():
        for arm in arm_names:
            metrics.append([field,val,arm,*stats(subset,arm)])
            if field in ('pool','sample'):
                for label in ('Rhodophyta','stramenopiles','animals','green_plants'):
                    focal_rows.append([field,val,label,arm,*focal(subset,arm,label)])
    anchors={r['taxid']:r for r in read(HERE/'anchors.tsv')}
    names={r['taxid']:r['organism'] for r in read(HERE/'sources.tsv')}
    hosts=[]
    for field,sub in [('mix',main),('nonexact',[r for r in main if (r['identity'],r['coverage'])!=('1.00000000','1.00000000')]),
                      ('expression',[r for r in rows if r['sample']=='expression'])]:
        for t in anchors:
            same=[r for r in sub if r['taxid']==t]
            called=[r for r in sub if r['species_taxid']==t]
            good=sum(r['taxid']==t for r in called)
            unseen=sum(r['taxid'] not in anchors and names[r['taxid']].split()[0]==names[t].split()[0] for r in called)
            hosts.append([field,names[t],t,len(same),len(called),good,len(called)-good,unseen,pct(good,len(called)),pct(good,len(same))])
            if field=='mix':
                checks['species_'+t]=bool(called and good/len(called)>=.99 and good/len(same)>=.5 and unseen==0)
    with staging(out) as d:
        write_tsv(d/'metrics.tsv','axis value method n mapped_truth assigned correct wrong abstained recall_pct precision_pct'.split(),metrics)
        write_tsv(d/'focal.tsv','axis value lineage method true called correct wrong recall_pct precision_pct'.split(),focal_rows)
        write_tsv(d/'species.tsv','set organism taxid true called correct wrong unrepresented_congener_errors precision_pct recall_pct'.split(),hosts)
        write_tsv(d/'predictions.tsv',list(rows[0]),[list(r.values()) for r in rows])
        write_tsv(d/'recovery_only.tsv',list(rows[0]),[list(r.values()) for r in rows if r['channel']=='recovery_only'])
        record=dict(checks=checks,passed=all(checks.values()),protocol=digest(PLAN),origin=digest(profile/'origin.json'),
                    outputs={p.name:digest(p) for p in d.iterdir()})
        (d/'validation.json').write_text(json.dumps(record,indent=2)+'\n')
        print(checks)

if __name__=='__main__':evaluate(*map(Path,sys.argv[1:]))
