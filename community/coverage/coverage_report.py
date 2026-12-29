"""Small offline validation report. Bar width uses all labeled records as denominator."""
from pathlib import Path
import csv
d=Path(__file__).resolve().parent
def scores(key):
    with (d/'scores'/(key+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def render():
    text=['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Environmental RNA-seq | Reference coverage</title>
<style>body{margin:auto;max-width:950px;padding:3vw 5vw 5vw;color:#172937;font:16px/1.52 -apple-system,BlinkMacSystemFont,Arial,sans-serif}
small{color:#426277;letter-spacing:.08em}h1,h2{font-family:Georgia,serif;line-height:1.12;font-weight:normal}h1{font-size:clamp(32px,5vw,50px);max-width:770px;margin:16px 0}
h2{font-size:28px;margin-top:40px}a{color:#00685c}p{max-width:800px}
div.scroll{overflow-x:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:15px}
th,td{text-align:right;padding:8px 7px;border-bottom:1px solid #dae3e6;white-space:nowrap}
th{font-size:14px;color:#385462}th:first-child,td:first-child{text-align:left}
.bar{display:flex;background:#e6ebee;border-radius:3px;overflow:hidden;min-width:150px;height:15px}
i{display:inline-block;width:12px;height:12px}.yes{background:#00786a}.no{background:#c35b21}.na{background:#e6ebee}
section{border-top:3px solid #00786a;margin:30px 0 0;padding-top:20px}
@media print{body{font-size:10pt}tr,table{break-inside:avoid}*{print-color-adjust:exact}}</style>
<small>ENVIRONMENTAL RNA-SEQ &nbsp; / &nbsp; 0.10.0-dev</small>
<h1>How well do assignments hold up when relatives are missing?</h1>
<p>The independent coral study supplied separate host and symbiont reference sets. We withheld the entire symbiont genus. The Tara comparison uses published catalog labels. Agreement in either dataset is a check on classification, not an organism identification.</p>
<section><b>Broad lineage</b> &nbsp; <i class="yes"></i> Agrees &nbsp; <i class="no"></i> Disagrees &nbsp; <i class="na"></i> Unassigned
<p>The baseline had only 46 dinoflagellate proteins. The expanded and guarded analyses used the same masked panel. The guard can withhold a call. It cannot promote a recovery candidate.</p>''']
    def table(labels,rows):
        text.append('<div class="scroll"><table><thead><tr>'+''.join('<th>'+v+'</th>' for v in labels)+'</tr></thead><tbody>')
        for row in rows:text.append('<tr>'+''.join('<td>'+str(v)+'</td>' for v in row)+'</tr>')
        text.append('</tbody></table></div>')
    keys={'base':'Baseline','standard':'Expanded','guarded':'Guarded'}
    a=scores('classification')
    lines=[]
    for k,label in [('alga','Symbiont'),('host','Coral'),('genus_absent','Absent genera'),('tara_dino','Tara Dinophyceae')]:
        for r in a:
            if r['cohort']!=k or r['rank']!='lineage':continue
            total,good,bad,none=[int(r[v]) for v in ('scorable','correct','disagree','abstain')]
            bar=f'<div class="bar"><i class="yes" style="height:100%;width:{100*good/total:.4f}%"></i><i class="no" style="height:100%;width:{100*bad/total:.4f}%"></i></div>'
            lines.append([label,keys[r['panel']],bar,f'{good:,}',f'{bad:,}',f'{none:,}'])
    table(['Source','Panel','All labeled records','Agree','Disagree','No call'],lines)
    text.append('''</section><h2>Relative expression at 72 versus 48 hours</h2>
<p>Three colonized coral larval pools per time point. Each row compares a classifier fit with the matching source-bin fit at BH &lt; 0.05. Shared calls must also agree in direction. Read each row separately. The ranks overlap.</p>''')
    lines=[]
    for r in scores('study_de'):
        if r['method']!='Wald' or r['arm']=='source' or r['target'] not in ('89954','2864','6073'):continue
        label={'89954':'Symbiont order','2864':'Symbiont class','6073':'Coral phylum'}[r['target']]
        lines.append([label,r['mode'],keys[r['arm']],*[('Skipped' if r[x]=='NA' else f'{int(r[x]):,}') for x in ('tested','calls','reference','same_direction')]])
    table(['Group','Mode','Panel','Tested','DE','Source DE','Shared'],lines)
    text.append('''<p>The DE columns show DESeq2 Wald tests. The edgeR sensitivity fit had no adjusted discoveries. The two source matrices were quantified separately. This comparison tests sensitivity to membership and normalization. A new call need not be a false positive, and the original response to colonization was a different contrast.</p>
<h2>Known expression changes with two classes withheld</h2>
<p>These are two earlier controlled mixtures. A correct detection requires the right rank, a planted change and the right direction. Some taxonomic labels are missing from the source taxonomy.</p>''')
    lines=[]
    for r in scores('known_changes'):
        if r['method']!='Wald' or r['contrast']!='response' or r['mode']=='known':continue
        lines.append([r['rank'].capitalize(),r['mode'],'Guarded' if r['policy']=='guarded' else 'Standard',*[f'{int(r[x]):,}' for x in ('planted','testable','calls','correct','wrong_taxon')]])
    table(['Rank','Mode','Policy','Planted','Testable','DE','Correct','Wrong taxon'],lines)
    text.append('''<p>The guard trades sensitivity for fewer incorrect assignments. Changes in community composition can still produce apparent responses within a rank.</p>
<section><a href="README.md">Interpretation</a> &nbsp; <a href="scores/classification.tsv">Classification</a> &nbsp; <a href="scores/study_de.tsv">All study fits</a> &nbsp; <a href="scores/known_changes.tsv">Controls</a> &nbsp; <a href="REPRODUCE.md">Reproduce</a></section></html>''')
    return '\n'.join(text)
if __name__=='__main__':(d/'report.html').write_text(render())
