"""Write an offline report directly from the validated score files."""
from pathlib import Path
import csv,json,html
base=Path(__file__).resolve().parent
def read(file):
    with (base/'validation/scores'/(file+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def build():
    summary=json.loads((base/'validation/scores/score.json').read_text())
    scores=summary['species']
    table=read('by_species')
    active=['checked_first','checked_multi']
    rows=[]
    for tax in sorted((e for e in table if e['rule']==active[1] and int(e['n'])),key=lambda t:-int(t['correct'])):
        hits=[int(next(e['correct'] for e in table if e['species']==tax['species'] and e['rule']==m)) for m in active]
        rows.append('<tr><th scope="row"><i>'+html.escape(tax['name'])+'</i></th>'+
                    ''.join('<td><div class="bar"><b style="width:%.4f%%"></b></div>%d</td>'%(n/2.4,n) for n in hits)+
                    '<td>'+('%+d'%(hits[1]-hits[0]) if hits[0]!=hits[1] else '0')+'</td></tr>')
    a,b=[scores[k] for k in active]
    assert (a['correct'],b['correct'],a['wrong'],b['wrong'])==(190,231,0,0)
    assert scores['screened']['wrong']==86
    assert [(e['called'],e['correct']) for e in summary['default']]==[(2098,2050),(2,2),(277,259)]
    assert summary['chimera_lineage_calls']==3 and not b['chimera_calls']
    d=summary['change']
    assert (d['correct_gained'],d['correct_lost'],d['correct_retained'])==(62,21,169)
    data={'results':read('expression'),'species':scores}
    return doc.replace('@rows',''.join(rows)).replace('@data',json.dumps(data,separators=(',',':')))
doc="""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Which species can we distinguish?</title>
<style>
body{font:16px/1.5 system-ui,sans-serif;color:#192e36;background:#faf9f5;margin:0}
main{max-width:940px;margin:auto;padding:3.2rem 5vw}
h1,h2{font:normal 2.6rem/1.14 Georgia,serif;letter-spacing:-.02em;margin:1rem 0}
h2{font-size:1.75rem;margin-top:2.6rem}p{max-width:77ch}small,footer{color:#435e62}
small{letter-spacing:.1em;font-weight:700}strong,a{color:#086459}a{text-underline-offset:3px}
section{background:#fff;border-top:3px solid #156b61;padding:.3rem 1.2rem 1rem;margin:1.4rem 0}
table{border-collapse:collapse;width:100%;font-size:.93rem;font-variant-numeric:tabular-nums}
td,th{text-align:right;padding:.43rem .5rem;border-bottom:1px solid #d4dfdc;vertical-align:middle}
th:first-child{text-align:left}tbody th{font-weight:400}thead th{font-size:.85rem;color:#345c63}
.bar{display:inline-block;width:clamp(48px,13vw,145px);height:10px;background:#eaefed;margin-right:1rem;text-align:left}
.bar b{display:block;height:100%;background:#56718e}td:nth-child(3) b{background:#09776b}
select{font:inherit;padding:.4rem .6rem;background:white;color:#075d55;border:1px solid #527572;border-radius:.3rem}
label{display:inline-block;margin:0 .8rem .6rem 0}footer{margin-top:2.3rem;border-top:1px solid #9bb4ae;padding-top:1rem}
.scroll{overflow-x:auto}td{white-space:nowrap}.note{padding-left:1rem;border-left:3px solid #ae622e}
@media(max-width:630px){body{font-size:15px}main{padding-top:1.4rem}h1{font-size:2.1rem}.bar{display:none}td,th{padding:.35rem}section{padding:.3rem .55rem}}
</style>
<main>
<small>ENVIRONMENTAL RNA-SEQ &nbsp; / &nbsp; 0.8 &nbsp; / &nbsp; VALIDATION</small>
<h1>Which species can we distinguish?</h1>
<p>Two reference strains helped with two species and cost ten calls in a third. Across ten represented species, the calibrated comparison recovered <strong>231 of 2,400</strong> transcripts (9.63%), up from 190 (7.92%). Neither calibrated method assigned a wrong species in this mixture.</p>
<section><p><strong>Correct assignments out of 240 per species</strong></p>
<div class="scroll"><table><thead><tr><th>Known source</th><th>One strain</th><th>Multi-strain</th><th>Change</th></tr></thead><tbody>@rows</tbody></table></div>
<p>169 calls were shared, 62 were gained and 21 were lost. Zero means no accepted assignment. The seven species with zero calls failed the calibration requirements. Six of the ten species had a second usable strain.</p></section>
<p class="note">Without calibration, the combined screen made 86 wrong assignments to <i>Arabidopsis lyrata</i> from two missing relatives. Calibration withheld all assignments to this species. No species reached the 50% recall criterion.</p>
<h2>What reached differential expression testing?</h2>
<p>Three independent simulations used six libraries per condition. Each included 480 known changes across ten represented species. Adjusting for multiple tests within each fit used a 5% threshold.</p>
<label>Model <select id="method"><option value="Wald">DESeq2</option><option value="QL">edgeR</option></select></label>
<label>Species eligibility <select id="policy"><option value="checked">Calibrated</option><option value="raw">Uncalibrated</option></select></label>
<section aria-live="polite"><div class="scroll"><table><thead><tr><th>Assignment rule</th><th>Species fits<br>of 30</th><th>Testable<br>of 1,440</th><th>Detected<br>correctly</th><th>Incorrect<br>calls</th><th>False calls in<br>shift control</th></tr></thead><tbody id="result"></tbody></table></div>
<p id="conclusion"></p></section>
<noscript>See the linked expression table for both models.</noscript>
<p>Known labels show how the models perform when species identity is supplied. The shift control increased only missing relatives. Any change called for a represented species in that control is false. No recovery candidate entered the inferred species fits.</p>
<h2>Focal and exploratory modes</h2>
<p>Both modes agreed on all 4,880 entries. Of 4,800 single-source queries, 2,098 received a default lineage. The assigned lineage was correct for 2,050 (97.71% precision). Recovery held 277 additional candidates, 259 correct. Of 80 artificial chimeras, three received a lineage and none received a species.</p>
<footer><a href="validation/scores/by_species.tsv">Species counts</a> &nbsp; · &nbsp; <a href="validation/scores/expression.tsv">Expression tests</a> &nbsp; · &nbsp; <a href="validation/scores/by_fit.tsv">Individual fits</a> &nbsp; · &nbsp; <a href="README.md">Interpretation</a></footer>
</main>
<script>
const study=@data;
const el=id=>document.getElementById(id);
function update(){
 const calibrated=el('policy').value==='checked';
 const ids=calibrated?['checked_first','checked_multi','known']:['first','screened','known'];
 const names=['One strain','Multi-strain','Known labels'];
 const get=(id,contrast)=>study.results.find(r=>r.mask===id && r.contrast===contrast && r.method===el('method').value);
 el('result').innerHTML=ids.map((id,i)=>{
  const x=get(id,'response'),y=get(id,'shift');
  return '<tr><th scope="row">'+names[i]+'</th>'+[x.fit,x.testable_changes,x.correct,x.calls-x.correct,y.calls].map(n=>'<td>'+n+'</td>').join('')+'</tr>';
 }).join('');
 const r=get(ids[1],'response');
 const percent=(n,d)=>(100*n/d).toFixed(1)+'%';
 el('conclusion').textContent='The multi-strain analysis detected '+r.correct+' of '+r.testable_changes+' testable changes ('+percent(r.correct,r.testable_changes)+') and '+percent(r.correct,r.planted)+' of all known changes. Of '+r.calls+' calls, '+(r.calls-r.correct)+' were incorrect ('+percent(r.calls-r.correct,r.calls)+').';
}
el('method').onchange=el('policy').onchange=update;
update();
</script></html>"""
if __name__=='__main__':
    (base/'report.html').write_text(build())
