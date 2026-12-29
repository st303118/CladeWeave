"""Generate a standalone view of the lineage results."""
from draw import *
def build():
    raw={k:list(read(HERE9/'scores'/(k+'.tsv'))) for k in ('classification','expression')}
    raw['classification']=[r for r in raw['classification'] if r['subset'] in ('all','nonidentical')]
    return template.replace('INSERT_DATA',json.dumps(raw,separators=(',',':')))
template="""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Lineage resolution and differential expression</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f8f8f4;color:#16333e;font:16px/1.5 system-ui,sans-serif}
main{max-width:980px;margin:auto;padding:3rem 4vw}h1,h2{font:2.65rem/1.1 Georgia,serif;letter-spacing:-.02em;margin:1rem 0}
h2{font-size:1.72rem;margin-top:2rem}small{letter-spacing:.12em;color:#455c63;font-weight:650}
p{max-width:80ch}strong,a{color:#096454}a{text-underline-offset:3px}
label{display:inline-block;margin:0 1rem .5rem 0}select{background:white;padding:.45rem;border:1px solid #7b9397;border-radius:.25rem;font:inherit;color:#134556}
section{border-top:3px solid #146f67;background:#fff;padding:1rem;margin:.75rem 0}table{width:100%;font-size:.94rem;font-variant-numeric:tabular-nums;border-collapse:collapse}
th,td{text-align:right;padding:.6rem;border-bottom:1px solid #e0e7e6}th:first-child{text-align:left}thead th{color:#455c63;font-size:.84rem}
.wrap{overflow:auto}.bars{display:grid;gap:1rem;margin:.5rem 0 1.4rem}.row{display:grid;grid-template-columns:4.5rem 1fr 4rem;gap:.6rem;align-items:center}
.track{height:1.2rem;background:#e9eeed;display:flex}.found{background:#0e7366}.miss{background:#89afc9}
.row b{text-align:right}.key{font-size:.88rem}.key b{display:inline-block;height:.8rem;width:.8rem;margin:0 .2rem 0 .65rem}
aside{padding:.2rem 1rem;border-left:3px solid #a65828;background:#faf2e7}footer{margin-top:2rem;font-size:.9rem}strong{font-weight:650}
@media(max-width:580px){main{padding:1.5rem 4vw}h1{font-size:2rem}section{padding:.7rem}td,th{padding:.3rem}.row{font-size:.9rem}}
</style>
<main>
<small>ENVIRONMENTAL RNA-SEQ / VALIDATION 0.9</small>
<h1>How many expression changes survived classification?</h1>
<p>Two mixtures contained 5,760 transcripts and 1,152 known expression changes. At class level the exploratory DESeq2 analysis correctly detected 663 changes. Broader groups also picked up more differences when only the species proportions changed.</p>
<h2>Taxonomic assignments</h2>
<label><input id="omit" type="checkbox"> Exclude 193 exact nucleotide matches from this table</label>
<section><div class="wrap"><table><thead><tr><th>Rank</th><th>Queries</th><th>Assigned</th><th>Correct</th><th>Precision</th><th>Recall</th></tr></thead><tbody id="tax"></tbody></table></div>
<p>All six classes were represented. Seven genera and two families were missing. Of 43 family errors, 34 came from one missing kelp family. The analysis kept 183 recovery candidates separate.</p></section>
<h2>Detection by taxonomic rank</h2>
<label>Mode <select id="mode"><option value="exploratory">Exploratory</option><option value="focal">Focal</option><option value="known">Known labels</option></select></label>
<label>Method <select id="method"><option value="Wald">DESeq2</option><option value="QL">edgeR</option></select></label>
<section aria-live="polite">
<p id="scope"></p>
<p class="key"><b class="found"></b> Correct detection <b class="miss"></b> Testable but missed <b style="background:#e9eeed"></b> Outside correct tests</p>
<div class="bars" id="bars"></div>
<div class="wrap"><table><thead><tr><th>Rank</th><th>Known<br>changes</th><th>Testable</th><th>Correct<br>detections</th><th>Incorrect<br>calls</th><th>All DE<br>calls</th></tr></thead><tbody id="response"></tbody></table></div>
<p>Each bar spans all known changes in the selected scope. A correct detection requires the source group and direction to agree. All counts use a 5% adjusted P value threshold within each trial and contrast.</p>
</section>
<h2>Control comparisons</h2>
<section><div class="wrap"><table><thead><tr><th>Rank</th><th>Independent<br>null</th><th>Class-wide<br>increase</th><th>Species<br>turnover</th></tr></thead><tbody id="controls"></tbody></table></div>
<p>No gene-specific changes were introduced in these controls. The first two columns count calls when relative expression was unchanged. Turnover altered the mixture by increasing one species per multi-species genus 2.5-fold.</p></section>
<aside><p><strong>What can we infer?</strong> A transcript can increase in a lineage because more of its source species was present. Even perfect taxonomic labels leave this ambiguity. Choose the rank from the biological question before examining the DE results.</p></aside>
<footer><a href="scores/classification.tsv">Classification</a> · <a href="scores/expression.tsv">All contrasts</a> · <a href="scores/by_group.tsv">Individual groups</a> · <a href="evidence/subgroups.tsv">Composition review</a> · <a href="README.md">Methods and interpretation</a></footer></main>
<script>
const data=INSERT_DATA, el=k=>document.getElementById(k), ranks=['genus','family','class'];
const pct=v=>(100*v).toFixed(2)+'%', row=(rank,vals)=>'<tr><th scope="row">'+rank+'</th>'+vals.map(x=>'<td>'+x+'</td>').join('')+'</tr>';
function redraw(){
 const mode=el('mode').value,method=el('method').value;
 const get=(rank,arm)=>data.expression.find(r=>r.rank===rank && r.mode===mode && r.method===method && r.contrast===arm);
 el('tax').innerHTML=data.classification.filter(r=>r.subset===(el('omit').checked?'nonidentical':'all')).map(r=>row(r.rank,[r.queries,r.assigned,r.correct,pct(r.precision),pct(r.recall)])).join('');
 el('scope').textContent=mode==='focal'?'Different targets at each rank. The prespecified taxon IDs are 2879, 3065 and 3166. Each target has its own denominator and correction.':mode==='known'?'Positive control using the true source of every transcript. All 1,152 changes enter the analysis.':'All eligible lineages. Adjustment pools tests across groups at each rank. The denominator includes all 1,152 changes.';
 const response=ranks.map(r=>get(r,'response'));
 el('bars').innerHTML=response.map(r=>'<div class="row"><span>'+r.rank+'</span><div class="track"><span class="found" style="width:'+pct(r.correct/r.planted)+'"></span><span class="miss" style="width:'+pct((r.testable-r.correct)/r.planted)+'"></span></div><b>'+(100*r.correct/r.planted).toFixed(1)+'%</b></div>').join('');
 el('response').innerHTML=response.map(r=>row(r.rank,[r.planted,r.testable,r.correct,r.calls-r.correct,r.calls])).join('');
 el('controls').innerHTML=ranks.map(rank=>row(rank,['null','scale','turnover'].map(s=>get(rank,s).calls))).join('');
}
for(const id of ['mode','method','omit'])el(id).onchange=redraw;
redraw();
</script></html>"""
if __name__=='__main__':(HERE9/'report.html').write_text(build())
