"""Build the offline paired-read report from the exported tables."""
import csv
import json
from pathlib import Path
from html import escape

ROOT = Path(__file__).resolve().parent
E = ROOT/'evidence'
STUDIES = [('plant','Arabidopsis thaliana','GSE339580'),('diatom','Phaeodactylum tricornutum','GSE186035')]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def table(names,records):
    def row(tag,items):
        return '<tr>'+''.join('<'+tag+'>'+escape(str(v))+'</'+tag+'>' for v in items)+'</tr>'
    return '<div class="scroll"><table><thead>'+row('th',names)+'</thead><tbody>'+''.join(row('td',r) for r in records)+'</tbody></table></div>'


def study(key,name,acc):
    path = E/key
    m = json.loads((path/'evidence.json').read_text())
    quant = read(path/'quant.tsv')
    samples = {r['sample']:r['condition'] for r in read(path/'samples.tsv')}
    kept = sum(int(r['kept_pairs']) for r in quant)
    mapped = sum(int(r['mapped_pairs']) for r in quant)
    n = m['final']['records']
    groups = read(path/'exploratory_groups.tsv')
    chosen = next(r for r in groups if r['group']==str(m['taxid']))
    bars=[]
    for r in quant:
        s=r['sample']
        pct=float(r['percent_mapped'])
        bars.append(f'<div class="bar"><span>{escape(s)}<small>{escape(samples[s])}</small></span><div class="track"><i style="width:{pct}%"></i></div><b>{pct:.1f}%</b></div>')
    rows=[(label,format(m['channels'].get(ch,0),','),f"{m['channels'].get(ch,0)/n:.1%}") for ch,label in
          [('primary','Primary lineage'),('coding','Coding only'),('recovery_only','Recovery only'),('unresolved','Unresolved')]]
    return f'''<article><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}">{acc}</a>
<h2><em>{name}</em></h2><div class="large">{mapped/kept:.1%}</div>
<p>{mapped:,} of {kept:,} retained pairs mapped to the pooled assembly.</p>
<div class="bars">{''.join(bars)}</div>
<h3>Evidence for {n:,} transcripts</h3>
{table(['Category','Count','Share'],rows)}
<p>Of {int(chosen["selected"]):,} assigned to class {chosen["group"]}, {chosen["eligible"]} passed the count filter.</p>
<details><summary>Library counts and supporting tables</summary>
{table(['Run','Kept pairs','Mapped'],[(r['sample'],r['kept_pairs'],r['mapped_pairs']) for r in quant])}
<p><a href="evidence/{key}/representation.tsv">Fragment estimates</a> · <a href="evidence/{key}/ranks/assignments.tsv">Rank calls</a> · <a href="evidence/{key}/exploratory_groups.tsv">Skipped groups</a></p></details>
</article>'''


def render():
    body = ''.join(study(*s) for s in STUDIES)
    summaries=[]
    for k,_,_ in STUDIES:
        x,=read(E/k/'exploratory_summary.tsv')
        summaries.append([k.capitalize(),x['eligible'],x['calls'],x['sensitivity_calls'],x['shared_same_direction']])
    tests=[]
    for trial,setting in [('normalized','On'),('controls','Off')]:
        rows=read(E/trial/'controls.tsv')
        for mode in ['focal','exploratory']:
            results=[]
            for method in ['QL','Wald']:
                col=mode+'_'+method
                tested=[r for r in rows if r[col+'_bh'] not in ('','NA')]
                sig=[r for r in tested if float(r[col+'_bh'])<.05]
                true=sum(float(r[col+'_lfc'])*int(r['expected_log2FC'])>0 for r in sig)
                results.extend([true,len(sig)-true])
            tests.append([setting,mode.capitalize(),len(tested),sum(int(r['expected_log2FC'])!=0 for r in tested),*results])
    doc="""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Paired RNA-seq validation</title>
<style>
*{box-sizing:border-box}body{margin:0 auto;padding:32px 20px 48px;max-width:1080px;background:#fafaf7;color:#193239;font:16px/1.5 system-ui,sans-serif}
h1,h2,h3,p{margin:0 0 .7rem}h1{font:600 clamp(28px,4vw,44px)/1.16 Georgia,serif;margin-top:10px}
h2{font:600 23px/1.2 Georgia,serif;margin-top:.5em}h3{font-size:16px}a,summary{color:#006458}
header,footer{padding-block:18px;border-top:3px solid #21534e}header p,section p{max-width:82ch}
main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,390px),1fr));gap:18px}
article,section{background:white;border:1px solid #d4dfda;border-radius:8px;padding:23px}
section{margin:18px 0}article:nth-child(2){--accent:#436e9e}.large{font-size:33px;font-weight:680;color:var(--accent,#126e60)}
.bars{margin:12px 0 22px}.bar{display:grid;grid-template-columns:111px 1fr 53px;gap:6px;align-items:center;font-size:13px;margin:8px 0}
.bar small{display:block;color:#516568}.bar b{text-align:right}.track{background:#edf1ef;height:10px;border-radius:3px}
.track i{display:block;background:var(--accent,#14816e);height:100%;border-radius:3px}
.scroll{overflow-x:auto}table{width:100%;font-size:14px;border-collapse:collapse;margin:10px 0 16px;font-variant-numeric:tabular-nums}
td,th{text-align:right;border-bottom:1px solid #dbe4e2;padding:.5em}th{background:#eff4f1}td:first-child,th:first-child{text-align:left}
summary{cursor:pointer}footer{font-size:14px}@media print{article,section{break-inside:avoid}body{font-size:13px}}
</style></head><body>
<header><strong>Environmental RNA-seq &nbsp; / &nbsp; 0.12.0-dev</strong>
<h1>Paired reads to lineage-level expression</h1>
<p>We tested two independent public studies with the first 18,000 pairs from each library. Each bar shows the percentage of retained pairs that mapped to its study's pooled assembly. The scale runs from 0 to 100%.</p></header>
<main>"""+body+"""</main><section><h2>Which transcripts entered the tests?</h2>
<p>Only primary calls at the selected rank could enter a model. Coding, recovery and unresolved records stayed in the catalog. Only one class per study had enough observations to fit a model, so both modes tested the same set.</p>"""
    doc+=table(['Study','Eligible','edgeR QL','DESeq2 Wald','Shared direction¹'],summaries)
    doc+="""<p>¹ Significant by both methods with the same sign. All calls use BH-adjusted P &lt; 0.05 by method and contrast. These shallow subsets test the workflow. They cannot establish treatment effects.</p></section>
<section><h2>Known changes in two artificial lineages</h2>
<p>Both assemblies recovered all 76 templates. The four templates absent from the reference panels stayed out of testing. Each lineage contained six planted changes. A correct call passed the cutoff in the expected direction. Extra calls came from unchanged templates.</p>"""
    doc+=table(['Trinity normalization','Mode','Tested','Planted','QL correct','QL extra','Wald correct','Wald extra'],tests)
    return doc+"""<p>The two runs used the same artificial libraries. This example checks assignment and direction. See the <a href="../fine/report.html">repeated simulations</a> for evidence on statistical calibration.</p></section>
<footer><a href="README.md">Study notes</a> · <a href="REPRODUCE.md">Reproduce the tests</a> · <a href="../../RAW_READS.md">Run the workflow</a></footer></body></html>
"""


if __name__=='__main__':
    (ROOT/'report.html').write_text(render())
