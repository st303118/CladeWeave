"""Trace source errors and paired coding-to-mRNA losses in the saved alignments."""
from evaluate import *

def trace(scores,root,out):
    m=json.loads((scores/'validation.json').read_text())
    require(digest(scores/'predictions.tsv')==m['outputs']['predictions.tsv'],'Changed predictions')
    rows={r['id']:r for r in read(scores/'predictions.tsv')}
    plan=json.loads(PLAN.read_text())
    require(verified(root/'broad')[0]==m['inputs']['primary'],'Wrong search')
    pairs=defaultdict(dict)
    errors=[]
    evidence={}
    for r in read_gz(root/'broad/evidence.tsv.gz'):
        k=r['transcript_id']
        t=rows[k]
        if t['sample'] in ('CDS','mRNA'):pairs[t['taxid'],t['locus']][t['sample']]=(t,r)
        if t['sample'] in plan['mix_n'] and t['primary'] not in (t['group'],UNKNOWN):
            errors.append([k,t['sample'],t['taxid'],t['locus'],t['group'],t['primary'],t['tier'],t['evidence'],
                           *[r['info:'+f] for f in ('best_accession','best_taxid','pident','aligned_aa','query_coverage','nt_state')]])
            if t['primary']==plan['target']:evidence[k]=True
    lost=[]
    for (tid,locus),pair in pairs.items():
        t,a=pair['CDS']
        u,b=pair['mRNA']
        if t['primary']==t['group'] and u['primary']==UNKNOWN:
            lost.append([tid,locus,t['id'],u['id'],a['length_nt'],b['length_nt'],a['info:best_accession'],b['info:best_accession'],
                         a['info:query_coverage'],b['info:query_coverage'],b['info:reason'],b['info:decision']])
    with staging(out) as d:
        write_tsv(d/'incorrect.tsv','id mixture taxid locus source predicted tier evidence best_accession best_taxid identity aligned_aa query_coverage nt_state'.split(),errors)
        write_tsv(d/'lost_on_mRNA.tsv','taxid locus cds_id mrna_id cds_length mrna_length cds_top mrna_top cds_coverage mrna_coverage mrna_protein_reason mrna_decision'.split(),lost)
        with gzip.open(root/'broad/subjects.tsv.gz','rt') as source,(d/'false_focal_hits.tsv').open('w') as dest:
            dest.write(next(source))
            for line in source:
                if line.split('\t')[0] in evidence:dest.write(line)
        rec=dict(source=digest(Path(__file__)),false_focal_queries=len(evidence),incorrect=len(errors),paired_losses=len(lost),
                 same_accession=sum(bool(r[6]) and r[6]==r[7] for r in lost),
                 below_half_coverage=sum(bool(r[9]) and float(r[9])<0.50 for r in lost),
                 files={p.name:digest(p) for p in d.iterdir()})
        (d/'audit.json').write_text(json.dumps(rec,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':trace(*map(Path,sys.argv[1:]))
