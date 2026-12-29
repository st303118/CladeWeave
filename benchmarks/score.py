"""Score every public query, including the cases where no lineage is assigned."""
from pathlib import Path
from collections import Counter
import csv,gzip,json,hashlib,sys
from itertools import zip_longest
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from envrna import digest,write_tsv
from search import require

def score(base,calls):
    plan=json.loads((base/'challenge.json').read_text())
    require(digest(base/'truth.tsv')==plan['truth'],'changed truth')
    run=json.loads((calls/'run.json').read_text())
    require(run['input_sha256']['fasta']==plan['fasta']==digest(base/'queries.fa'),'wrong input')
    require(run['db']['source_sha256']==plan['search_panel'],'wrong panel')
    truth={r['id']:r for r in csv.DictReader((base/'truth.tsv').open(),delimiter='\t')}
    require(len(truth)==plan['records'],'truth count')
    matrices=Counter()
    outcomes=Counter()
    called=Counter()
    assignments=[]
    for mode,sha in run['manifests'].items():
        manifest=calls/mode/'manifest.json'
        require(digest(manifest)==sha,'bad profile')
        require(digest(calls/mode/'catalog.tsv.gz')==json.loads(manifest.read_text())['output_sha256']['catalog.tsv.gz'],'different catalog')
    with gzip.open(calls/'focal/catalog.tsv.gz','rt') as a,gzip.open(calls/'exploratory/catalog.tsv.gz','rt') as b:
        for r,e in zip_longest(csv.DictReader(a,delimiter='\t'),csv.DictReader(b,delimiter='\t')):
            require(r and e and r['transcript_id']==e['transcript_id'] and r['lineage']==e['lineage'],'mode mismatch')
            require((r['role']=='target_candidate')==(r['lineage']=='Rhodophyta'),'target mismatch')
            name=r['transcript_id']
            t=truth.pop(name)
            kind,origin=t['test'],t['expected']
            pred=r['lineage']
            outcome='abstained' if pred=='unresolved' else 'correct' if pred==origin else 'incorrect'
            for group in (origin,'ALL'):
                outcomes[kind,group,outcome]+=1
            if pred!='unresolved':called[kind,pred]+=1
            matrices[kind,origin,pred]+=1
            assignments.append((name,kind,origin,pred,outcome,r['info:reason'],r['info:best_accession']))
    require(not truth,'missing benchmark items')
    results=[]
    def rate(a,b):return round(100*a/b,2) if b else ''
    for kind in ['cds','short','shuffled']:
        for group in sorted({g for k,g,v in outcomes if k==kind}):
            right,wrong,un=[outcomes[kind,group,x] for x in ('correct','incorrect','abstained')]
            n=right+wrong+un
            # Precision uses all predictions of this group, including false positives from other origins.
            predictions=right+wrong if group=='ALL' else called[kind,group]
            test=kind!='shuffled'
            results.append([kind,group,n,right,wrong,un,rate(right,n) if test else '',
                            rate(right,predictions) if test else '', rate(un,n)])
    write_tsv(calls/'metrics.tsv',['test','origin','total','correct','wrong','unresolved',
              'recall_pct','precision_pct','unresolved_pct'],results)
    write_tsv(calls/'confusion.tsv',['test','origin','prediction','n'],
              [list(k)+[v] for k,v in sorted(matrices.items())])
    write_tsv(calls/'predictions.tsv',['id','test','origin','prediction','outcome','reason','accession'],assignments)
    for row in results:
        if row[1]!='negative': print(*row)
if __name__=='__main__': score(Path(sys.argv[1]),Path(sys.argv[2]))
