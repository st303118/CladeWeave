"""Audit one fitted taxon under a two-condition design. Diagnostic tests never replace the primary results."""
import argparse, math, statistics, subprocess
from pathlib import Path
import lineage_de as de
from lineage_de import require,digest
MODEL=Path(__file__).with_name('model_audit.R')
TESTS='wald lr_de lr_edge q_chi q_f ql ql_trend'.split()

def close(a,b):
    return a==b or ('NA' not in (a,b) and math.isclose(float(a),float(b),rel_tol=1e-8,abs_tol=1e-270))

def check_and_summarize(results,refit,taxid,counts):
    records=list(de.table(refit))
    ids=[r['id'] for r in records]
    require(len(ids)>=20 and len(set(ids))==len(ids),'Empty, too small or repeated diagnosis')
    expected={(k,m) for k in ids for m in ('Wald','QL')}
    reproduced={}
    for r in de.table(results):
        if r['taxid']!=taxid:continue
        key=(r['id'],r['method'])
        require(key in expected,'Unexpected contrast, row or duplicate')
        expected.remove(key)
        reproduced[key]=r
    require(not expected,'Missing fitted rows')
    hits={}
    for key in TESTS:
        adjusted=de.adjust([dict(p=r[key],lfc=r['lfc']) for r in records])
        hits[key]={k for k,a in zip(ids,adjusted) if a!='NA' and a<.05}
        if key in ('wald','ql'):
            method,fc=('Wald','lfc') if key=='wald' else ('QL','lfc_ql')
            for r,q in zip(records,adjusted):
                old=reproduced[r['id'],method]
                require(close(old['p'],r[key]) and close(old['log2FoldChange'],r[fc]) and
                        close(old['within_group_bh'],q),'Refit does not reproduce fitted results')
    counts_by_id={r['id']:[round(float(n)) for n in list(r.values())[1:]] for r in de.table(counts)}
    by_id={r['id']:r for r in records}
    w,q=hits['wald'],hits['ql']
    def median(group,k):
        return statistics.median(float(by_id[i][k]) for i in group) if group else 'NA'
    def match(k):
        r=by_id[k]
        return float(r['lfc'])*float(r['lfc_ql'])>0
    def stable(k):
        r=by_id[k]
        return min(float(r[v])*float(r['lfc']) for v in ['min_loo','max_loo'])>0
    def evidence(k):
        out=[k,'both' if k in w&q else 'Wald' if k in w else 'QL',int(match(k)),int(stable(k)),counts_by_id[k].count(0)]
        for m in ('Wald','QL'):
            row=reproduced[k,m]
            out.extend(row[f] for f in ('log2FoldChange','p','within_group_bh','report_bh'))
        return out
    summary=dict(taxid=taxid,n=len(records),**{key:len(group) for key,group in hits.items()},
                 shared=len(w&q),wald_only=len(w-q),ql_only=len(q-w),same_direction=sum(map(match,w|q)),
                 union=len(w|q),loo_sign_stable=sum(map(stable,w|q)),wald_chi_overlap=len(w&hits['q_chi']),
                 wald_finite_overlap=len(w&hits['q_f']),ql_chi_overlap=len(q&hits['q_chi']),
                 median_df=median(ids,'df'),wald_median_df=median(w,'df'),
                 wald_median_dispersion=median(w,'disp_de'),wald_median_working_nb=median(w,'disp_nb'),
                 wald_only_with_zeros=sum(0 in counts_by_id[k] for k in w-q))
    return summary,[evidence(k) for k in sorted(w|q)]

COLUMNS='id within_group_call same_direction descriptive_sign_stable zeros'.split()+[m+'_'+k for m in ['wald','ql'] for k in ('log2FC','raw','within_bh','reported_bh')]
def review(fit,samples,counts,lengths,taxid,out):
    original=digest(fit/'run.json')
    info=de.load(fit/'run.json')
    require(taxid.isdigit() and int(taxid)>1 and len({r['condition'] for r in de.table(samples)})==2,'One taxon, two conditions required')
    paths=dict(samples=samples,counts=counts,lengths=lengths,model=de.MODEL,driver=Path(de.__file__))
    def validate():
        require(digest(fit/'run.json')==original and all(info['inputs'][k]==digest(p) for k,p in paths.items()),'Changed inputs')
        require({'de.tsv','labels.tsv'}<=info['outputs'].keys() and
                all(digest(fit/k)==v for k,v in info['outputs'].items()),'Changed fit')
        require(any(r['taxid']==taxid for r in de.table(fit/'de.tsv')),'No such fitted group')
    validate()
    with de.staging(out) as w:
        refit=w/'audit.tsv'
        subprocess.run(['Rscript','--vanilla',MODEL,samples,fit/'labels.tsv',counts,lengths,taxid,refit],check=True)
        validate()
        summary,hits=check_and_summarize(fit/'de.tsv',refit,taxid,counts)
        de.write_tsv(w/'comparison.tsv',COLUMNS,hits)
        de.save(w/'review.json',dict(fit=original,script=digest(MODEL),driver=digest(Path(__file__)),
             scope='Within-group BH. Retain report_bh from the original fit for inference. Intermediate tests and leave-one-out mean ratios are diagnostics.',
             summary=summary,outputs={p.name:digest(p) for p in w.iterdir()}))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['fit','samples','counts','lengths','out']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--taxid',required=True)
    review(**vars(p.parse_args()))
