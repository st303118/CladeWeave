"""Recount raw-read evidence and check the two testing families without external tools."""
from pathlib import Path
from collections import Counter, defaultdict
import math
import sys
import tempfile
from audit import ROOT, HERE, STUDIES, ra, de, digest, require
from fixture import build
from strand_check import verdict

E = HERE/'evidence'


def inputs(study):
    p = HERE/(study+'.tsv')
    rows = list(de.table(p))
    orientation = E/'inputs'/(study+'_orientation.json')
    proof = ra.load(orientation)
    raw = ra.load(E/'inputs'/(study+'_subset.json'))
    require(raw['manifest']==digest(p) and len(rows)==len(raw['records'])==len(proof['data']) and
            len({r['unit'] for r in rows})==len({r['sample'] for r in rows})==len(rows), 'Study manifest')
    require(len(ra.design(rows))==2,'Two arms expected')
    for r,v,w in zip(rows,raw['records'],proof['data']):
        require(r['sample']==v['run']==w['sample'] and w['sampled']==v['pairs']==18000 and
                w['direction']==verdict(w['FR'],w['RF'])=='RF' and w['FR']+w['RF']<=w['sampled'], 'Orientation')
        for k in ('R1','R2'):
            require(v[k]['file_sha256']==w[k.lower()+'_sha256'] and
                    v[k]['prefix_bytes']==3145728<int(r[k+'_bytes']), 'Read prefix')
    return rows,raw,orientation


def verify_fits(folder,meta,groups):
    by_mode = {}
    for mode in ('exploratory','focal'):
        info = meta['analyses'][mode]
        target = str(meta['taxid'])
        sizes = {k:len(v) for k,v in groups.items() if mode=='exploratory' or k==target}
        if not sizes and mode=='focal':
            require(info['status']=='no_target_assignments','Focal skip')
            continue
        table = list(de.table(folder/(mode+'_groups.tsv')))
        require(table==info['groups'] and {r['group']:int(r['selected']) for r in table}==sizes, 'Group size')
        expected = set()
        for g in table:
            members = groups[g['group']]
            eligible = [k for k,v in members.items() if v[0]]
            positive = sum(members[k][1] for k in eligible)
            reason = 'few_eligible' if len(eligible)<20 else ('few_normalizers' if positive<10 else 'ok')
            require(g['reason']==reason and int(g['eligible'])==len(eligible) and
                    int(g['fitted'])==int(reason=='ok'), 'Group filtering')
            if reason=='ok':expected.update(eligible)
        rows = list(de.table(folder/(mode+'.tsv')))
        calls=defaultdict(Counter)
        fits={}
        for method in ('QL','Wald'):
            block = [r for r in rows if r['method']==method]
            require({r['id'] for r in block}==expected and len(block)==len(expected), 'Test membership')
            for r,bh in zip(block,de.adjust([dict(p=r['p'],lfc=r['log2FoldChange']) for r in block])):
                require(r['id'] in groups[r['taxid']] and (bh==r['report_bh']=='NA' or
                    (bh!='NA' and r['report_bh']!='NA' and math.isclose(float(r['report_bh']),bh,abs_tol=1e-12))) and
                    int(r['significant'])==int(bh!='NA' and bh<.05), 'Testing family')
                calls[r['taxid']][method]+=int(r['significant'])
                fits[r['id'],method] = r
        require(len(fits)==len(rows) and info['summary']==list(de.table(folder/(mode+'_summary.tsv'))), 'Result size')
        require({r['taxid'] for r in info['summary']}==set(calls), 'Test summary')
        for r in info['summary']:
            require(int(r['calls'])==calls[r['taxid']]['QL'] and int(r['sensitivity_calls'])==calls[r['taxid']]['Wald'],
                    'Recounted calls differ')
        by_mode[mode]=fits
    focal = by_mode.get('focal',{})
    require(len(focal)==meta['matched_tests'],'Incomplete paired comparisons')
    for k,r in focal.items():
        other = by_mode['exploratory'][k]
        for field in ['p','log2FoldChange','within_group_bh']:
            a,b = r[field],other[field]
            require(a==b or math.isclose(float(a),float(b),abs_tol=1e-14,rel_tol=1e-8),'Fit changed')


def study_result(study):
    rows,raw,orientation = inputs(study)
    folder = E/study
    m = ra.load(folder/'evidence.json')
    require(all(digest(folder/key)==v for key,v in m['files'].items()) and
            m['orientation']['proof']==digest(orientation) and (m['target'],m['taxid'])==STUDIES[study], 'Input identity')
    n = m['final']['records']
    require(m['unfiltered']['records']>=n>0 and sum(m['channels'].values())==n,'Reference size')
    require(len(m['modes'])==4 and all(s['checked']==n for s in m['modes'].values()) and
            all(m['modes'][a+'_focal']==m['modes'][a+'_exploratory'] for a in ('base','broad')), 'Profile modes')
    names = [r['sample'] for r in rows]
    require(list(de.table(folder/'samples.tsv'))==[{k:r[k] for k in ('sample','condition')} for r in rows], 'Sample labels')
    qc,quant = [list(de.table(folder/k)) for k in ('qc.tsv','quant.tsv')]
    require([r['sample'] for r in qc]==names==[r['sample'] for r in quant], 'Sample order')
    amounts = Counter()
    for r in de.table(folder/'representation.tsv'):
        require(not r['taxid'] or r['channel']=='primary', 'Secondary evidence in DE')
        amounts[r['sample']]+=float(r['estimated_fragments'])
    for x,y,v in zip(qc,quant,raw['records']):
        t = x['sample']
        require(m['raw'][t]=={k:v[k]['file_sha256'] for k in ('R1','R2')}, 'Read identity')
        require(int(x['raw_pairs'])==int(x['kept_pairs'])+int(x['removed_pairs'])==18000 and
                int(x['kept_pairs'])==int(y['kept_pairs'])>=int(y['mapped_pairs'])>0 and y['format']=='ISR' and
                abs(amounts[t]-int(y['mapped_pairs']))<=.0005*n+.02, 'Fragment totals')
    rank = folder/'ranks'
    assignments = list(de.labels(rank,'class','exploratory',None))
    require(Counter(ch for _,ch,_ in assignments)==m['channels'],'Evidence channels')
    require(all(ch=='primary' for _,ch,g in assignments if g),'Secondary membership')
    min_n = min(ra.design(rows).values())
    data = {}
    total = Counter()
    for r in de.table(folder/'NumReads.tsv'):
        values = [float(r[s]) for s in names]
        require(r['id'] not in data and all(math.isfinite(x) and x>=0 for x in values),'Counts')
        data[r['id']] = (sum(round(v)>=10 for v in values)>=min_n, all(round(v)>0 for v in values))
        total.update(dict(zip(names,values)))
    require(len(data)==n and all(abs(total[s]-amounts[s])<.01 for s in names),'Quantification totals')
    lengths=list(de.table(folder/'EffectiveLength.tsv'))
    require(len(lengths)==n and {r['id'] for r in lengths}==data.keys() and all(
        math.isfinite(float(r[s])) and float(r[s])>0 for r in lengths for s in names),'Length table')
    groups = defaultdict(dict)
    for k,_,g in assignments:
        if g:groups[g][k]=data[k]
    verify_fits(folder,m,groups)
    print(study,n,'transcripts',m['channels'],sum(int(r['mapped_pairs']) for r in quant),'mapped pairs',
          m['matched_tests'],'matching focal and exploratory test rows')


def controls(label='controls'):
    f=E/label
    m=ra.load(f/'controls.json')
    require(all(digest(ROOT/k)==h for k,h in m['assembly_source'].items()) and
            m['quant_source']==digest(ROOT/'raw_quant.py') and m['workflow_source']==digest(ROOT/'raw_workflow.py'),
            'Control run used a different build')
    require(digest(f/'controls.tsv')==m['table'] and digest(HERE/'fixture.py')==m['fixture'],'Control identities')
    with tempfile.TemporaryDirectory() as tmp:
        source=Path(tmp)/'artificial'
        build(source)
        require(digest(source/'truth.tsv')==m['truth'],'Wrong truth table')
        truth={r['source']:r for r in de.table(source/'truth.tsv')}
    rows=list(de.table(f/'controls.tsv'))
    require(len(rows)==m['final']['records'] and set(truth)-{r['source'] for r in rows}==set(m['unassembled']), 'Control completeness')
    for r in rows:
        t=truth[r['source']]
        require(t['class']==r['truth_class'] and t['reference']==r['in_panel'] and t['effect']==r['expected_log2FC']
                and (not r['class'] or (r['class']==t['class'] and r['in_panel']=='1' and r['channel']=='primary')),
                'Control origin mismatch')
    for mode in ('focal','exploratory'):
        for method in ('QL','Wald'):
            prefix=mode+'_'+method
            tested=[r for r in rows if r[prefix+'_bh'] and r[prefix+'_bh']!='NA']
            require(tested and all(r['class'] and (mode=='exploratory' or r['class']=='9000011') for r in tested),
                    'Wrong control test membership')
            sig=[r for r in tested if float(r[prefix+'_bh'])<.05]
            true=[r for r in sig if float(r[prefix+'_lfc'])*float(r['expected_log2FC'])>0]
            print(mode,method,len(tested),'tested',len(true),'correctly directed calls',len(sig)-len(true),'other calls')


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--controls-only',action='store_true',help='Check the artificial studies and the public input records only')
    args=ap.parse_args()
    hashes=ra.load(HERE/'checksums.json')
    require(all((ROOT/k).resolve().is_relative_to(ROOT) and digest(ROOT/k)==h for k,h in hashes.items()), 'Evidence changed')
    controls()
    controls('normalized')
    for key in STUDIES:
        if args.controls_only:
            inputs(key)
        else:
            study_result(key)
    if not args.controls_only:
        import render
        proof=ra.load(E/'refit.json')
        require(proof['refit']==digest(HERE/'refit.py'), 'Refit script differs')
        for key in STUDIES:
            for mode in ['focal','exploratory']:
                result=proof['comparisons'][key+'_'+mode]
                f=E/key/(mode+'.tsv')
                require(result['identical_sha256']==digest(f) and result['groups']==digest(E/key/(mode+'_groups.tsv'))
                        and result['rows']==sum(1 for r in de.table(f)), 'Refit results differ')
        require((HERE/'report.html').read_text()==render.render(), 'Report differs from the saved tables')
    if args.controls_only:print('Controls and public input records checked. Public result verification was not requested.')
