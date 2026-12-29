"""Check stored decisions and recount expression benchmarks offline using the shipped tables."""
from pathlib import Path
import csv
import hashlib
import json
import tempfile

P=Path(__file__).resolve().parent
from inputs_public import require,read,digest
import check_stress,expression_metrics,method_metrics,followup

def check():
    inputs=P/'audit'
    d=P/'results'
    files=json.loads((P/'checksums.json').read_text())
    for name,h in files.items():
        require(digest(P/name)==h,'Changed '+name)
    def mirror(root,names):
        for k,v in names.items():(root/k).write_bytes((d/v).read_bytes())
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp)
        mirror(root,{'tests.tsv':'benchmark_tests.tsv','tasks.tsv':'tasks.tsv','allocation.tsv':'allocation.tsv',
                     'alternative.tsv':'alternative.tsv','paired.tsv':'paired.tsv','stress_tests.tsv':'fragment_tests.tsv'})
        for p in (inputs/'stress').glob('*.tsv'):(root/p.name).write_bytes(p.read_bytes())
        check_stress.check(root,root,d,root/'checked')
        expression_metrics.evaluate(inputs/'sim',inputs/'red',root,d,root/'results')
        method_metrics.summarize(root,root,root/'paired')
        followup.summary(d/'calibration.tsv',root/'calibration_summary.tsv')
        for a in ('checked','results','paired'):
            for p in (root/a).iterdir():require(p.read_bytes()==(d/p.name).read_bytes(),p.name)
        require((root/'calibration_summary.tsv').read_bytes()==(d/'calibration_summary.tsv').read_bytes(),'Model calibration')
    samples={'common','rare','absent'}
    rows=list(read(d/'predictions.tsv'))
    joins=[r for r in rows if r['sample'] in samples]
    require(len(rows)==len({r['id'] for r in rows})==10180 and len(joins)==7000,'Feature count')
    recovered=[r for r in rows if r['channel']=='recovery_only']
    require(recovered==list(read(d/'recovery_only.tsv')) and all(r['primary']=='unresolved' and not r['species_taxid']
            for r in recovered),'Disjoint recovery')
    for arm in ('expanded','primary','recovery_only','original','coding_only'):
        observed=next(r for r in read(d/'metrics.tsv') if r['axis']=='pool' and r['method']==arm)
        called=[r for r in joins if r[arm]!='unresolved']
        require(int(observed['assigned'])==len(called) and int(observed['correct'])==sum(x[arm]==x['group'] for x in called),
                'Assignment totals '+arm)
    print('Verified the shipped benchmark tables, model checks, calls and separate recovery records.')

if __name__=='__main__':check()
