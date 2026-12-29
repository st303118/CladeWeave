"""Assess species dependence and the difference between a lineage and a single host."""
from evaluate import *
from statistics import median
def check(results,out):
    meta=json.loads((results/'validation.json').read_text())
    require(digest(results/'predictions.tsv')==meta['outputs']['predictions.tsv'],'Unverified input')
    plan=json.loads(PLAN.read_text())
    rows=list(read(results/'predictions.tsv'))
    species={r['taxid']:r['organism'] for r in read(HERE/'sources.tsv')}
    main=[r for r in rows if r['sample'] in plan['mix_n']]
    loo=[]
    for t,n in species.items():
        rest=[r for r in main if r['taxid']!=t]
        a,b=(stats(rest,k) for k in ARMS[:2])
        loo.append([t,n,a[0],a[6],b[6],round(b[6]-a[6],4),a[7],b[7],round(b[7]-a[7],4)])
    host=[]
    for label in ('common','rare'):
        pool=[r for r in main if r['sample']==label]
        for t,n in species.items():
            sel=[r for r in pool if r['taxid']==t]
            if not sel or sel[0]['group']!=plan['target']:continue
            genus=n.split()[0]
            for profile in ARMS:
                calls=[r for r in pool if r[profile]==plan['target']]
                hit=sum(r['taxid']==t for r in calls)
                con=sum(r['taxid']!=t and species[r['taxid']].split()[0]==genus for r in calls)
                rest=sum(r['group']==plan['target'] for r in calls)-hit-con
                host.append([label,n,profile,len(sel),len(calls),hit,con,rest,len(calls)-hit-con-rest,pct(hit,len(calls))])
    coverage=[]
    for truth in sorted({r['group'] for r in main}):
        for arm in ARMS:
            for source in ['intact','partial','noncoding']:
                a=[r for r in main if r['group']==truth and (r['region'].startswith(source) or
                        (source=='noncoding' and r['region']=='UTR_only'))]
                if not a:continue
                b=[r for r in a if r[arm]==truth]
                def med(q):return median(int(x['end'])-int(x['start']) for x in q) if q else ''
                coverage.append([truth,arm,source,len(a),len(b),pct(len(b),len(a)) if truth!='outside' else '',med(a),med(b)])
    with staging(out) as stage:
        write_tsv(stage/'leave_one_out.tsv','taxid excluded n base_recall new_recall recall_change_pp base_precision new_precision precision_change_pp'.split(),loo)
        write_tsv(stage/'host_proxy.tsv','mixture hypothetical_host method host_loci focal_calls host_calls other_same_genus other_red_algae not_red host_fraction_pct'.split(),host)
        write_tsv(stage/'coverage.tsv','source method region n correct recall_pct median_length median_correct_length'.split(),coverage)
        (stage/'audit.json').write_text(json.dumps(dict(input=meta['outputs']['predictions.tsv'],script=digest(Path(__file__)),
              files={p.name:digest(p) for p in stage.iterdir()}),indent=2,sort_keys=True)+'\n')
if __name__=='__main__':check(*map(Path,sys.argv[1:]))
