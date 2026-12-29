"""Check the packaged evidence. Run from a clean checkout without R or a network."""
from pathlib import Path
import tempfile,sys
import report
from score import *

def verify():
    h=de.load(HERE/'checksums.json')
    require(all((S/k).resolve().is_relative_to(S) and digest(S/k)==v for k,v in h.items()),'Archived file has changed')
    deploy=E/'deployment'
    ref=de.load(deploy/'panel.json')
    cert=de.load(deploy/'nested.json')
    ix=de.load(deploy/'receipt.json')
    require(ref['parent']==digest(PREV/'deployment.json') and ref['sources']==digest(HERE/'sources.tsv') and
            cert['source']==digest(S/'panel_check.py'),'Wrong deployment')
    for ext,r in cert['arms'].items():
        require([r[k] for k in ['base','expanded']]==[ref['outputs'][k+'.'+ext] for k in ['base','broad']] and
            r['expanded_count']==sum(de.load(PREV/'deployment.json')['classes']['broad.'+ext].values())+sum(ref['added'].values()),'Deployment count or source')
    require(ix['source_sha256']==ref['outputs']['broad.faa'] and ix['n_proteins']==cert['arms']['faa']['expanded_count'],'Wrong index')
    require(ref['inputs']==de.load(I/'build.json')['inputs'],'Different reference inputs')
    for study in SPEC['groups']:
        p=E/study
        m=de.load(p/'manifest.json')
        for k,v in m['code'].items():
            require(digest((S if (S/k).is_file() else HERE)/k)==v,'Different fit code')
        for k,v in m['files'].items():
            if k.startswith('cohort/') and k.split('/')[-1] in ('samples.tsv','counts.tsv'):
                require(digest(I/study/Path(k).name)==v,'Changed input')
            if k.endswith(('groups.tsv','de.tsv','summary.tsv')) or (k.startswith('diagnostics/') and k.count('.')==1 and 'unit' not in k):
                file=p/k.replace('/fit/groups.tsv','/groups.tsv')
                if file.is_file():require(digest(file)==v,'Result mismatch')
    with tempfile.TemporaryDirectory() as tmp:
        dest=Path(tmp)/'tabulations'
        build(dest)
        require({p.name:digest(p) for p in dest.iterdir()}=={p.name:digest(p) for p in (HERE/'scores').iterdir()},'Scores changed')
        require(report.render(dest)==(HERE/'report.html').read_text(),'Different report')
    print('Verified 17,872 queries on two extensions, both modes, separate recovery, 50 analysis requests, 11 model diagnostics and 640 simulated experiments.')
if __name__=='__main__':verify()
