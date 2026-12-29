"""Score frozen tests against hidden labels, with a matched protein-only comparison."""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import zip_longest
import json,sys,csv,gzip

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from envrna import digest,write_tsv,RESERVED
from taxonomy import Taxonomy
from confidence import decide
from search import require,proteins,parse_header
from challenge import EXPECTED

def verify(r):
    rec=json.loads((r/'run.json').read_text())
    for name,h in rec['outputs'].items():
        require(digest(r/name)==h,name)
    for mode,h in rec['manifests'].items():
        require(digest(r/mode/'manifest.json')==h,mode)
        for name,v in json.loads((r/mode/'manifest.json').read_text())['output_sha256'].items():
            require(digest(r/mode/name)==v,mode+'/'+name)
    return rec

def catalogs(r,target):
    with gzip.open(r/'focal/catalog.tsv.gz','rt') as a,gzip.open(r/'exploratory/catalog.tsv.gz','rt') as b:
        for x,y in zip_longest(csv.DictReader(a,delimiter='\t'),csv.DictReader(b,delimiter='\t')):
            require(x and y,'Missing record')
            g=x['lineage']
            require(x.pop('role')==('unresolved' if g=='unresolved' else 'target_candidate' if g==target else 'other_candidate'),'Bad focal role')
            require(y.pop('role')==('unresolved' if g=='unresolved' else 'lineage_candidate'),'Bad exploratory role')
            require(x==y,'Mode difference')
            yield x

def score(root,run,tax,out):
    out.mkdir()
    plan=json.loads((root/'challenge.json').read_text())
    for name,h in plan['output_sha256'].items():require(digest(root/name)==h,name)
    old=verify(root/'original')
    new=verify(run)
    require(old['input_sha256']['fasta']==new['input_sha256']['fasta']==digest(root/'queries.fa'),'Wrong queries')
    require(new['nt_search']['reference']==digest(root/'panel.fna') and new['db']['source_sha256']==digest(root/'panel.faa'),'Wrong panel')
    require(old['db']['source_sha256']==digest(root/'legacy.faa'),'Wrong baseline')
    tree=Taxonomy(tax/'nodes.dmp',tax/'merged.dmp')
    require(digest(tax/'nodes.dmp')==new['input_sha256']['nodes'] and
            digest(tax/'merged.dmp')==new['input_sha256']['merged'],'Taxonomy change')
    with (root/'truth.tsv').open() as f:truth={r['id']:r for r in csv.DictReader(f,delimiter='\t')}
    tally=Counter()
    tier_counts=Counter()
    rows=[]
    loci=defaultdict(set)
    totals=Counter()
    observed=Counter()
    effects=Counter()
    for r,o in zip_longest(catalogs(run,'Rhodophyta'),catalogs(root/'original','Rhodophyta')):
        require(r and o and r['transcript_id']==o['transcript_id'],'Query mismatch')
        key=r['transcript_id']
        true=truth.pop(key)
        sample,g=true['sample'],true['origin']
        require(g==('control' if sample=='shuffled' else EXPECTED[int(true['taxid'])]),'Incorrect truth')
        loc=(true['taxid'],true['locus'])
        require(sample not in loci[loc],'Duplicate locus')
        loci[loc].add(sample)
        totals[sample]+=1
        info={k[5:]:v for k,v in r.items() if k.startswith('info:')}
        prot=info['protein_call']
        cand,tier,_=decide(prot,info,'no_hit',dict(state='no_alignment'),None,tree)
        calls={'prior':o['lineage'],'expanded_protein':prot if prot not in RESERVED else 'unresolved',
               'protein_tiered':cand if tier in ('supported','corroborated') else 'unresolved',
               'combined':r['lineage'],'corroborated_only':r['lineage'] if info['tier']=='corroborated' else 'unresolved'}
        require(calls['combined']==(info['candidate'] if info['tier'] in ('corroborated','supported') else 'unresolved'),'Bad tier')
        for arm,label in calls.items():
            tally[sample,arm,g,label]+=1
        pred=info['candidate'] or 'unresolved'
        tier_counts[sample,info['tier'],'no_call' if pred=='unresolved' else 'correct' if pred==g else 'wrong']+=1
        effects[sample,calls['protein_tiered'],calls['combined']]+=1
        observed[calls['combined']]+=1
        rows.append((key,sample,true['assembly'],true['locus'],g,*calls.values(),info['tier'],pred,info['nt_call'],info['decision']))
    require(not truth and observed==new['counts']['lineage'] and len(loci)==3150 and
            all(s in ({'balanced','short','shuffled'},{'absent'},{'rare'},{'outside'}) for s in loci.values()),'Membership')
    require(totals==dict(balanced=2000,short=2000,shuffled=2000,rare=500,absent=450,outside=200),'Wrong mixture')
    def pc(a,b):return round(100*a/b,2) if b else ''
    def entries():
        for sample in sorted(totals):
            for arm in calls:
                m=[(g,h,v) for (k,t,g,h),v in tally.items() if k==sample and arm==t]
                for label in ['ALL']+sorted({g for g,h,v in m}|{'Rhodophyta'}):
                    group=[(g,h,v) for g,h,v in m if label in ('ALL',g)]
                    n=sum(v for g,h,v in group)
                    correct=sum(v for g,h,v in group if g==h)
                    unresolved=sum(v for g,h,v in group if h=='unresolved')
                    predicted=sum(v for g,h,v in m if h!='unresolved' and label in ('ALL',h))
                    yield [sample,arm,label,n,correct,n-correct-unresolved,unresolved,predicted,
                           predicted-correct,pc(correct,n) if sample not in ('shuffled','outside') else '',
                           pc(correct,predicted) if sample not in ('shuffled','outside') else '']
    write_tsv(out/'metrics.tsv','sample method group true_n correct wrong unresolved predictions false_positives recall_pct precision_pct'.split(),entries())
    write_tsv(out/'tiers.tsv','sample tier correct incorrect unassigned'.split(),
        ([k,t]+[tier_counts[k,t,s] for s in ('correct','wrong','no_call')] for k,t in sorted({(k,t) for k,t,s in tier_counts})))
    write_tsv(out/'predictions.tsv',['query','sample','assembly','locus','truth',*calls,'tier','suggestion','nt_call','decision'],rows)
    write_tsv(out/'changes.tsv','sample protein_tiered combined queries'.split(),[(*k,v) for k,v in sorted(effects.items())])
    write_tsv(out/'confusion.tsv','sample method truth label queries'.split(),[(*k,v) for k,v in sorted(tally.items())])
    print('Verified both modes and both panels:',len(rows),'queries',len(loci),'distinct loci')
if __name__=='__main__':score(*map(Path,sys.argv[1:]))
