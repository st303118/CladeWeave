"""Generate a self-contained validation report from the checked tabulations."""
from pathlib import Path
from html import escape
import csv

def render(folder):
    def read(k):
        with (folder/(k+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
    def table(cols,values):
        return ('<div><table><thead><tr>'+''.join('<th scope="col">'+s+'</th>' for s in cols.split('|'))+
            '</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+escape(str(v))+'</td>' for v in row)+'</tr>' for row in values)+'</tbody></table></div>')
    ranks=read('ranks')
    stats=read('diagnostics')
    tests=read('trials')
    source={'TAIR':'Arabidopsis','HS2':'Chlorella HS2','control':'Four controls','267566':'Skeletonema','29204':'Cyclotella','51714':'Volvox','1274662':'Coccomyxa'}
    def ranktab(arm,rank):
        index={(r['source'],r['policy']):r for r in ranks if r['panel']==arm and r['rank']==rank}
        return table('Source|Known or proxy|Standard matches|Revised matches|Standard conflicts|Revised conflicts|Revised unassigned',
            ([label,index[k,'fine']['known'],*[index[k,rule][metric] for metric in ['matched','discordant'] for rule in ['standard','fine']],
              index[k,'fine']['abstained']] for k,label in source.items()))
    parts=['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Fine ranks and expression tests</title><style>
body{color:#142e36;background:#fafafa;margin:0;font:16px/1.5 system-ui,sans-serif}
main{max-width:970px;margin:auto;padding:3%}h1,h2,h3{line-height:1.2}h1{font:clamp(32px,5vw,53px)/1.1 Georgia,serif;margin:.4em 0}
h2{margin:1.6em 0 .6em;border-top:2px solid #155b59;padding-top:.7em}p{max-width:80ch}div{overflow:auto}
table{font-size:14px;font-variant-numeric:tabular-nums;width:100%;border-collapse:collapse;text-align:right;background:white}
td,th{padding:8px;border-bottom:1px solid #cbd8d7}td:first-child,th:first-child{text-align:left}th{background:#164a53;color:white}
tr:nth-child(even){background:#edf4f4}summary,a,b{color:#005958}details,summary{margin:1em 0}summary{cursor:pointer;font-weight:650}
aside{padding:.7em 1em;border-left:4px solid #a04519;background:#fff0e5}small{letter-spacing:.1em}section{display:grid;grid-template-columns:130px 1fr 70px;align-items:center;gap:6px;margin:4px 0}
i{display:block;height:17px;background:#e3ebeb;position:relative}i:after{content:'';position:absolute;left:25%;top:-3px;bottom:-3px;border-right:2px solid #132937}
em{display:block;height:100%;background:#0b7978}.wald{background:#a54c1c}section b{text-align:right}@media print{details{break-inside:avoid}body{font-size:10pt}}
</style><main><small>ENVIRONMENTAL RNA-SEQ &nbsp; / &nbsp; 0.11.0-dev</small>
<h1>Which assignments hold up?</h1>
<p>The revised family rule found more correct matches in <em style="display:inline;background:none">Arabidopsis</em>. It also missed more known loci from the four control species. Keep it optional and validate each proposed reporting group.</p>
<aside>All 17,872 queries were retained. Focal and exploratory runs agreed on lineage. Recovery and coding candidates remained outside the classifier-based expression tests.</aside>
<h2>Family assignments with relatives present</h2>
<p>HS2 is the reported culture source. Its matches indicate agreement with that source, not verified sequence origin. The four control rows below the total show why pooled performance can be misleading.</p>''',ranktab('near','family')]
    for a,b in [('near','Other species from the same genera available'),('far','Both target genera absent')]:
        parts.append('<details><summary>'+b+'</summary>')
        for k in ['genus','family','order']:
            parts.extend(['<h3>'+k.title()+'</h3>',ranktab(a,k)])
        parts.append('</details>')
    parts.append('''<p>The taxonomy lacks an order for the 400 Coccomyxa loci. Excluding those loci leaves 1,200 controls with known orders. All 47 revised Cyclotella order calls disagreed with the source.</p>
<h2>Agreement between expression tests</h2>
<p>Counts use a 5% Benjamini–Hochberg threshold within each focal group. The two methods share the same observations and offsets. Agreement is a sensitivity check.</p>''')
    labels={'coral':'Dinoflagellates · class','TAIR':'Arabidopsis · family','HS2':'Chlorella HS2 · family'}
    parts.append(table('Focal group|Eligible|DESeq2|edgeR QL|Both|DESeq2 only|QL only',
        ([labels[r['study']],*[r[k] for k in ['n','wald','ql','shared','wald_only','ql_only']]] for r in stats
         if r['policy']=='near_fine' or (r['policy']=='standard' and r['rank']=='class'))))
    parts.append('''<p>The four dinoflagellate hits were absent from all three 48-hour estimates. Both methods estimated higher expression at 72 hours. Only 24 of 8,606 HS2 sequences entered the revised family fit. Five of its 12 QL calls also met the threshold in the full HS2 comparison.</p>
<h2>False discoveries with known changes</h2><p>Mean fraction of calls that were false in 64 fresh trials per setting. Each trial included 480 unchanged genes and 120 changed genes. The vertical line marks 5% on a 0–20% scale.</p>''')
    for r in tests:
        if r['stage']!='repeat' or r['design']!='mixed':continue
        if r['method']=='QL':
            parts.append('<h3>'+r['n']+' samples per condition, '+('variable' if r['dispersion']=='spread' else 'constant')+' dispersion</h3>')
        value=100*float(r['mean_fdp'])
        cls=r['method'].lower()
        parts.append(f'<section><span>{"edgeR QL" if cls=="ql" else "DESeq2 Wald"}</span><i><em class="{cls}" style="width:{value*5:.3f}%"></em></i><b>{value:.2f}%</b></section>')
    parts.append('''<p>With three samples and variable dispersion, edgeR detected 3.9% of twofold changes. With eight it detected 55.2%. A negative result in a small study can miss real effects.</p>
<details><summary>Complete-null trials and power</summary>''')
    parts.append(table('Samples per arm|Dispersion|Scenario|Method|Trials with calls|Mean false fraction|Twofold power|Fourfold power',
          ([r['n'],r['dispersion'],r['design'],r['method'],r['any']+'/'+r['trials'],*[('—' if r[k]=='NA' else f"{100*float(r[k]):.2f}%") for k in ['mean_fdp','power_twofold','power_fourfold']]] for r in tests if r['stage']=='repeat')))
    parts.append('</details><p>Details and source data &nbsp; '+ ' · '.join(f'<a href="scores/{k}.tsv">{k.replace("_"," ")}</a>' for k in ('ranks','channels','changes','fits','agreement','cohort_shares','diagnostics','candidates','trials'))+'</p></main></html>')
    return '\n'.join(parts)+'\n'
if __name__=='__main__':
    here=Path(__file__).resolve().parent
    (here/'report.html').write_text(render(here/'scores'))
