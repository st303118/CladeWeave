"""Summarize a completed lineage fit. Preserve the original testing family and both methods."""
from pathlib import Path
import argparse
import csv
from collections import Counter,defaultdict
import sample_design
from lineage_de import load,save,require,digest,table,adjust,staging,write_tsv
from model_review import close

def summarize(fit,out,primary='QL'):
    require(primary in ('QL','Wald'),'Specify a primary method before reviewing the results')
    path=fit/'run.json'
    h=digest(path)
    m=load(path)
    def verify():
        require(h==digest(path) and m['mode'] in ('focal','exploratory') and
            {'de.tsv','fit/groups.tsv','labels.tsv'}<=m['outputs'].keys() and
            all(digest(fit/name)==v for name,v in m['outputs'].items()),'Incomplete or changed analysis')
    verify()
    # New fits preserve the exact design R received. Legacy fits have only
    # the recorded baseline and the observed contrasts available for checking.
    contrasts=None
    if 'sample_design' in m.get('inputs',{}) or 'samples.tsv' in m['outputs'] or 'contrasts' in m:
        require('samples.tsv' in m['outputs'],'Missing fitted sample design')
        baseline,*contrasts=sample_design.design(sample_design.read_samples(fit/'samples.tsv'))
        require(m['baseline']==baseline and m.get('contrasts')==contrasts,'Recorded conditions differ from the fitted sample design')
    labels={}
    for r in table(fit/'labels.tsv'):
        require(r['id'] not in labels and (not r['group'] or r['channel']=='primary'),'Nonprimary or repeated feature')
        labels[r['id']]=r['group']
    sizes=Counter(k for k in labels.values() if k)
    groups={r['group']:r for r in table(fit/'fit/groups.tsv')}
    require(groups.keys()==sizes.keys() and all(int(groups[g]['selected'])==v for g,v in sizes.items()),'Wrong group totals')
    tests=defaultdict(dict)
    for r in table(fit/'de.tsv',quoting=csv.QUOTE_NONE):
        k=r['id']
        g=r['taxid']
        j=r['contrast'],r['method']
        require(labels.get(k)==g and g and groups[g]['fitted']=='1' and k not in tests[j] and
                r['rank']==m['rank'] and r['baseline']==m['baseline'] and r['method'] in ('Wald','QL'),'Invalid feature or group')
        tests[j][k]=r
    expected={g:int(r['eligible']) for g,r in groups.items() if r['fitted']=='1'}
    require(bool(tests)==bool(expected),'Test inventory mismatch')
    observed={c for c,_ in tests}
    sample_design.check_conditions([m['baseline'],*observed])
    if contrasts is not None:
        require(observed==(set(contrasts) if expected else set()),'Reported contrasts differ from the fitted sample design')
    for rows in tests.values():
        require(Counter(r['taxid'] for r in rows.values())==expected,'Missing features')
        for r,q in zip(rows.values(),adjust([dict(p=r['p'],lfc=r['log2FoldChange']) for r in rows.values()])):
            require(close(r['report_bh'],q) and int(r['significant'])==int(q!='NA' and q<.05),'Unexpected BH adjustment')
    other='Wald' if primary=='QL' else 'QL'
    summary=[]
    def emit():
        for contrast in sorted(observed):
            x,y=tests[contrast,primary],tests[contrast,other]
            require(x.keys()==y.keys() and x,'Method membership mismatch')
            counters=defaultdict(Counter)
            for k,r in x.items():
                s=y[k]
                g=r['taxid']
                a,b=[t['significant']=='1' for t in (r,s)]
                pair='unavailable' if 'NA' in (r['p'],s['p']) else ('same' if float(r['log2FoldChange'])*float(s['log2FoldChange'])>0 else 'different_or_zero')
                c=counters[g]
                c['primary']+=a
                c['secondary']+=b
                c['shared']+=a and b
                c['concordant']+=a and b and pair=='same'
                c['tested']+=r['p']!='NA'
                c['sensitivity_tested']+=s['p']!='NA'
                yield [k,m['rank'],g,m['baseline'],contrast,primary,other,pair,*[z[f] for z in (r,s) for f in ('log2FoldChange','p','report_bh','significant')]]
            for g,c in sorted(counters.items()):
                summary.append([g,contrast,expected[g],primary,c['tested'],c['primary'],other,c['secondary'],
                                c['shared'],c['concordant'],c['tested'],c['sensitivity_tested']])
    with staging(out) as w:
        write_tsv(w/'paired.tsv','id rank taxid baseline contrast primary sensitivity direction'.split()+
            [a+'_'+b for a in ('primary','sensitivity') for b in ('log2FC','p','report_bh','significant')],emit())
        # Keep the original columns and order. "tested" is the primary denominator.
        write_tsv(w/'summary.tsv',('taxid contrast eligible primary tested calls sensitivity sensitivity_calls '
                'shared shared_same_direction primary_tested sensitivity_tested').split(),summary)
        write_tsv(w/'skipped.tsv',['taxid','selected','eligible','reason'],([g,r['selected'],r['eligible'],r['reason']] for g,r in groups.items() if r['fitted']=='0'))
        verify()
        save(w/'review.json',dict(primary=primary,fit=h,source=digest(Path(__file__)),mode=m['mode'],adjustment=m['adjustment'],
                scope='Within-lineage relative abundance. Method agreement uses the same samples. Taxonomic validity needs independent evidence.',
                outputs={p.name:digest(p) for p in w.iterdir()}))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fit',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--primary',choices=['QL','Wald'],default='QL')
    summarize(**vars(p.parse_args()))
