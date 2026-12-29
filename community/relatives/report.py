"""Small offline report using the audited score tables."""
from pathlib import Path
import csv
import json
import sys

def render(p):
    def table(name):
        with (p/'results'/(name+'.tsv')).open() as f:
            return list(csv.DictReader(f,delimiter='\t'))
    doc="""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Close relatives in mixed RNA samples</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#192f38;background:#f7f8f5;font:16px/1.55 system-ui,sans-serif}
main{max-width:1020px;padding:30px 5% 60px;margin:auto}
header{border-top:4px solid #116c6a;padding-top:14px}
header small{letter-spacing:.1em;color:#116c6a;text-transform:uppercase;font-weight:650}
h1,h2{font:normal 38px/1.13 Georgia,serif;margin:22px 0 14px;letter-spacing:-.02em}
h2{font-size:27px;margin-top:35px}p{max-width:78ch}a{color:#115d62}nav{display:flex;gap:18px;flex-wrap:wrap;font-size:14px}
article{background:white;padding:22px 24px;border:1px solid #dfe6e2;border-radius:6px;margin-top:18px}
.chart{display:grid;grid-template-columns:9em 1fr 7em;align-items:center;gap:11px;margin:22px 0}
.bar{height:20px;background:#e3e8e8;display:flex}.bar span{display:block;height:100%}
.correct{background:#137773}.miss{background:#91b9c5}.wrong{background:#af4a29}
.num{text-align:right;font-variant-numeric:tabular-nums}
small,.key{color:#425d65;font-size:14px}.key i{width:12px;height:12px;display:inline-block;margin:0 6px 0 10px}
.key i:first-child{margin-left:0}.switch{display:flex;gap:4px;flex-wrap:wrap}
button{cursor:pointer;background:#fff;border:1px solid #87a6ac;border-radius:4px;font:inherit;padding:5px 16px;color:#192f38}
button[aria-pressed=true]{background:#143e4d;color:#fff}
table{width:100%;border-collapse:collapse;font-size:15px}td,th{padding:9px 6px;text-align:right;font-variant-numeric:tabular-nums;border-bottom:1px solid #e0e9e6}td:first-child,th:first-child{text-align:left}
.scroll{overflow:auto}.scroll table{min-width:580px}
@media(max-width:640px){.chart{grid-template-columns:6em 1fr 5em;gap:8px;font-size:13px}article{padding:12px}h1{font-size:31px}}
</style>
<main><header><small>Environmental RNA-seq &nbsp; / &nbsp; 0.7.0-dev</small>
<h1>When the closest species is missing</h1>
<p>In 20 algal samples, the revised screen withheld all 34 wrong species assignments. It also withheld 231 correct assignments. Only three species retained enough transcripts for an expression test.</p>
<nav><a href="README.md">Study design</a><a href="results/confusion.tsv">Source and assigned species</a><a href="results/by_fit.tsv">All model fits</a><a href="REPRODUCE.md">Reproduce</a></nav></header>
<h2>Which labels held up?</h2>
<p>Each mixture contained 2,400 transcripts from represented species and 2,400 from relatives absent from the species panel. The bars show correct and wrong calls among the 4,800. Gray indicates no species call.</p>
<article><div class="key"><i class="correct"></i>Correct <i class="wrong"></i>Wrong &nbsp; · &nbsp; Counts show correct / wrong</div>
<div class="chart" id="calls"></div>
<small>Thirty-three <i>S. marinoi</i> transcripts and one <i>S. japonicum</i> transcript had been assigned to <i>S. dohrnii</i>. The revised rule retained five of the 240 genuine <i>S. dohrnii</i> sequences.</small></article>
<h2>Where did the expression signal go?</h2>
<p>Three trials contained 1,440 planted expression changes in represented species. A change can go undetected if the transcript loses its species label, the group is too small to test, or the statistical test misses it.</p>
<article><div class="switch"><button aria-pressed="true" id="Wald">DESeq2</button><button aria-pressed="false" id="QL">edgeR</button></div>
<div aria-live="polite"><div class="chart" id="bars"></div>
<div class="key"><i class="correct"></i>Detected <i class="miss"></i>Tested and missed <i style="background:#e3e8e8"></i>Outside the correct test</div>
<div class="scroll"><table><thead><tr><th>Membership</th><th>Fits / 30</th><th>Changes tested</th><th>Detected</th><th>False calls¹</th></tr></thead><tbody id="fits"></tbody></table></div>
<p id="note"></p></div>
<small>¹ Separate control in which only the absent relatives increased. Each fit tests a species in one trial. Fewer fits mean fewer opportunities to detect both real and spurious changes.</small></article>
<h2>What can the pipeline report?</h2>
<p>Focal and exploratory classifications agreed. The broad profile correctly assigned 2,414 transcripts, missed 2,382 and mislabeled four. The 407 recovery candidates remain separate. None entered a classifier-selected expression test. Automatic species-specific DE stays disabled.</p>
<nav><a href="results/lineages.tsv">Lineage results</a><a href="results/by_species.tsv">By species</a><a href="results/extra_reference.tsv">Extra genome</a><a href="results/expression.tsv">Both methods</a></nav></main>
<script>
const scores=DATAHERE, labels=['Known','Earlier rule','Revised rule'], masks=['known','legacy','screened'];
function bar(label,first,second,total,color,count){
 return '<span>'+label+'</span><div class="bar"><span class="correct" style="width:'+100*first/total+'%"></span><span class="'+color+'" style="width:'+100*second/total+'%"></span></div><span class="num">'+count+'</span>'
}
document.getElementById('calls').innerHTML=scores.species.slice(0,2).map((s,i)=>bar(labels[i+1],s.correct,s.wrong,4800,'wrong',s.correct+' / '+s.wrong)).join('');
function draw(m){
 let bars='',fits='';
 for(const [i,k] of masks.entries()){
  const subset=scores.expression.filter(x=>x.mask===k && x.method===m),r=subset.find(x=>x.contrast==='response'),control=subset.find(x=>x.contrast==='shift');
  bars+=bar(labels[i],r.correct,r.testable_changes-r.correct,r.planted,'miss',(100*r.correct/r.planted).toFixed(1)+'%');
  fits+='<tr><td>'+labels[i]+'</td><td>'+r.fit+'</td><td>'+r.testable_changes+'</td><td>'+r.correct+'</td><td>'+control.calls+'</td></tr>';
  if(i===2)document.getElementById('note').textContent='After screening, '+r.correct+' of '+r.testable_changes+' testable changes were detected. The other '+(r.planted-r.testable_changes).toLocaleString('en-US')+' changes never reached their correct species test.';
 }
 document.getElementById('fits').innerHTML=fits;document.getElementById('bars').innerHTML=bars;
 for(const id of ['Wald','QL'])document.getElementById(id).setAttribute('aria-pressed',String(m===id))
}
for(const id of ['Wald','QL'])document.getElementById(id).onclick=()=>draw(id);
draw('Wald')
</script></html>"""
    return doc.replace('DATAHERE',json.dumps({x:table(x) for x in ['species','expression']}).replace('<',r'\u003c'))

if __name__=='__main__':
    folder=Path(__file__).resolve().parent
    (folder/'report.html').write_text(render(folder))
