"""Make a portable view of field agreement and the separate known-signal tests."""
from bench import *
def render(scores):
    data={k:list(read(scores/(k+'.tsv'))) for k in ['natural_channels','natural_ranks','challenge_ranks','control_ranks','expression']}
    subsets={'all','class_absent','class_present','class_unknown','class_2864','class_33836','class_75966',*PLAN['samples']}
    for key in data:
        data[key]=[r for r in data[key] if r.get('subset','all') in subsets]
    template="""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Environmental RNA-seq | Community validation</title>
<style>
*{box-sizing:border-box} body{max-width:1020px;margin:auto;padding:24px 4vw 60px;color:#172e39;background:#f8faf9;font:16px/1.52 system-ui,sans-serif}h1,h2{font-weight:630;line-height:1.14;letter-spacing:-.025em}h1{font-size:clamp(30px,4vw,44px);margin:.2em 0}h2{margin:1.5em 0 .5em;font-size:24px}
header{border-top:5px solid #006d67;padding-top:1em}header small{letter-spacing:.1em;font-weight:650;color:#246458}p{max-width:80ch}a{color:#07645e;text-underline-offset:3px}label{font-weight:600;display:inline-block;margin:0 1em .6em 0}select{display:block;margin-top:.25em;font:inherit;color:#263743;background:white;border:1px solid #96aaa8;border-radius:4px;padding:5px 10px;max-width:100%}section{overflow:auto}table{border-collapse:collapse;width:100%;background:white;font-variant-numeric:tabular-nums;font-size:14px}th,td{text-align:right;padding:10px 9px;border-bottom:1px solid #d8e1e0;white-space:nowrap}th{font-weight:620}thead{background:#e3edea}th:first-child,td:first-child{text-align:left}.muted{font-size:14px;color:#425762}.box{padding:12px 16px;background:#fff2d6;border-left:3px solid #925409}.bar{position:relative;width:130px;min-width:120px}.bar b{display:block;color:#063832;position:relative}.bar i{position:absolute;left:0;bottom:6px;top:6px;background:#9cddcd}footer{margin-top:28px}summary{cursor:pointer}select:focus-visible{outline:3px solid #217569}
</style>
<header><small>ENVIRONMENTAL RNA-SEQ &nbsp; / &nbsp; VALIDATION</small>
<h1>How much depends on the references?</h1>
<p>Nine plankton libraries from two Tara Oceans stations share 13,979 distinct catalog transcripts in this sample. The expression tests use a separate set of 60 simulated libraries with known changes.</p></header>
<h2>Agreement in natural communities</h2>
<p>Compare the pipeline with the published MATOU classifications. Both use sequence similarity. Agreement can flag reference problems, but cannot establish the true origin of a transcript.</p>
<label>Field sample<select id="sample"></select></label>
<label>Taxonomic level<select id="rank"><option value="lineage">Broad lineage</option><option>order</option><option>class</option><option>phylum</option></select></label>
<section id="agreement"></section>
<p class="muted">Each percentage uses calls with a published label at this level. The number with labels includes uncalled transcripts. Other conflicts count calls without a matching-rank label where the broader lineage disagrees. A dash means no comparable calls. Class coverage depends on the panel.</p>
<p class="box">Across all nine samples, only 26 of 78 multi-lineage order calls had an external order to check. At phylum, 319 of 326 comparable calls agreed. Another 80 phylum calls lacked an external phylum but conflicted with the published broad lineage.</p>
<section id="channels"></section>
<p class="muted">Focal target = stramenopiles. Focal and exploratory modes use the same assignments. Recovery and coding candidates are separate from primary calls and excluded from inference. Sample sizes refer to transcripts, not reads.</p>
<h2>Can the closest reference give the wrong order?</h2>
<p>We selected another 8,645 transcripts with published orders, including 6,645 stramenopiles. The two draws share no transcript IDs or identical sequence strings. This challenge deliberately overrepresents stramenopiles.</p>
<section id="challenge"></section>
<h2>Detection of known expression changes</h2>
<p>Each trial contained six libraries per condition. A detection requires an adjusted P below 0.05 with the correct direction and taxon. The denominator includes known changes that the classifier missed. A missing true rank excludes that transcript from the denominator.</p>
<label>Analysis<select id="mode"><option value="exploratory">Exploratory</option><option value="focal">Focal</option><option value="known">Known origin</option></select></label>
<label>Method<select id="method"><option value="Wald">DESeq2 Wald</option><option value="QL">edgeR quasi-likelihood</option></select></label>
<p id="modeinfo" class="muted"></p>
<section id="detection"></section>
<p class="muted">Testable = true changes in the correct group with a finite test. Calls include all significant results. Correct = the subset matching the reference rank, group and direction.</p>
<h2>Composition controls</h2>
<section id="control"></section>
<p class="box">When the abundance of one species changes, many transcripts change their share of a lineage’s RNA. The turnover and class-scaling controls contain no within-species regulation. Only the null comparison has unchanged mixture proportions and expression.</p>
<footer><a href="README.md">Interpretation</a> · <a href="scores/natural_ranks.tsv">Field results</a> · <a href="scores/expression.tsv">DE results</a> · <a href="REPRODUCE.md">Reproduce</a></footer>
<script>
const data=DATA_HERE
const el=id=>document.getElementById(id)
const name={ocean:'Algal',omit:'Two classes removed',diverse:'Multi-lineage',intact:'Algal',minus:'Two classes removed'}
const fmt=n=>Number(n).toLocaleString('en-US')
const td=n=>'<td>'+fmt(n)+'</td>'
const bar=(n,d)=>+d?'<td class="bar"><i style="width:'+100*n/d+'%"></i><b>'+(100*n/d).toFixed(1)+'%</b></td>':'<td>—</td>'
const row=(p,cells)=>'<tr><th scope="row">'+name[p]+'</th>'+cells+'</tr>'
const table=(id,t,rows)=>el(id).innerHTML='<table><thead><tr>'+t.split('|').map(s=>'<th scope="col">'+s+'</th>').join('')+'</tr></thead><tbody>'+rows.join('')+'</tbody></table>'
const options={all:'All distinct transcripts',class_2864:'Dinophyceae',class_absent:'Class missing from panel',class_present:'Class represented',class_unknown:'No class label',class_33836:'Coscinodiscophyceae',class_75966:'Trebouxiophyceae'}
for(const s of SAMPLES_HERE)options[s]=s
el('sample').innerHTML=Object.entries(options).map(([k,v])=>'<option value="'+k+'">'+v+'</option>').join('')
function update(){
 const sample=el('sample').value, rank=el('rank').value, mode=el('mode').value, method=el('method').value
 const panels=['diverse','ocean','omit']
 const get=(arr,p)=>arr.find(r=>r.panel===p && r.subset===sample && (!r.rank||r.rank===rank))
 table('agreement','Panel|Transcripts|With labels|Calls|Comparable|Agree|Agreement|Other conflicts',panels.map(p=>{
   const r=get(data.natural_ranks,p)
   return row(p,[r.n,r.reference,r.calls,r.comparable,r.agree].map(td).join('')+bar(r.agree,r.comparable)+td(r.no_label_broad_conflict))}))
 table('channels','Panel|Primary|Coding|Recovery|Unresolved|Focal calls|Focal agree / scored',panels.map(p=>{
   const r=get(data.natural_channels,p)
   return row(p,[r.primary,r.coding,r.recovery,r.unresolved,r.focal_called].map(td).join('')+'<td>'+fmt(r.focal_agree)+' / '+fmt(+r.focal_agree + +r.focal_disagree)+'</td>')}))
 table('challenge','Panel|Rank|Calls|Comparable|Agree|Agreement',data.challenge_ranks.filter(r=>r.subset==='all'&&['order','phylum'].includes(r.rank)).map(r=>row(r.panel,'<td>'+r.rank+'</td>'+[r.calls,r.comparable,r.agree].map(td).join('')+bar(r.agree,r.comparable))))
 const use=arm=>data.expression.filter(r=>r.mode===mode && r.method===method && r.contrast===arm && (mode!=='known'||r.panel==='ocean'))
 el('modeinfo').textContent={exploratory:'Adjusted across all tested groups within each contrast, rank and trial.',focal:'Prespecified order Chlamydomonadales and phylum Chlorophyta. Adjusted within the target.',known:'Positive control. The true labels replace all inferred assignments, so panel choice has no effect.'}[mode]
 const group=r=>'<td>'+r.rank+'</td>'
 name.ocean=mode==='known'?'True labels':'Algal'
 table('detection','Panel|Rank|Planted|Testable|Calls|Correct|Detected',use('response').map(r=>row(r.panel,group(r)+[r.planted,r.testable,r.calls,r.correct].map(td).join('')+bar(r.correct,r.planted))))
 table('control','Panel|Rank|Tested in null|Null calls|Turnover calls|Class scaling calls',use('null').map(r=>row(r.panel,group(r)+td(r.tested)+['null','turnover','scale'].map(a=>td(use(a).find(x=>x.panel===r.panel&&x.rank===r.rank).calls)).join(''))))
 name.ocean='Algal'
}
for(const k of ['mode','method','rank','sample'])el(k).onchange=update
update()
</script></html>
"""
    import json
    return template.replace('DATA_HERE',json.dumps(data,separators=(',',':'))).replace('SAMPLES_HERE',json.dumps(PLAN['samples']))
if __name__=='__main__':(HERE/'report.html').write_text(render(HERE/'scores'))
