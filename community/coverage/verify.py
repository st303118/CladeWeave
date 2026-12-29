"""Audit the saved evaluations without downloading biological references or running R."""
from evaluate import *
from controls import grade
def verify():
    for root in [HERE,HERE.parent/'field',HERE.parent/'lineage']:
        for key,val in de.load(root/'checksums.json').items():require(digest(root/key)==val,'Changed file '+key)
    from coverage_report import render
    require((HERE/'report.html').read_text()==render(),'Report mismatch')
    cohort=de.load(E/'cohort.json')
    require(cohort['outputs']['labels.tsv']==digest(E/'labels.tsv'),'Changed study labels')
    m=de.load(E/'panel.json')
    deployment=de.load(E/'deployment.json')
    sources=list(read(HERE/'sources.tsv'))
    require(deployment['sources']==m['sources']==digest(HERE/'sources.tsv')
            and not deployment['excluded'] and set(m['excluded'])=={70783,2486696,2562238,2952,878477,2562237,2562239}
            and {r['assembly'] for r in sources if r['role']=='add'}==set(m['added'])
            and {r['assembly'] for r in sources}==set(deployment['added']),'Holdout mismatch')
    for panel in (m,deployment):
        for ext in ['faa','fna']:
            first=panel['classes']['base.'+ext]
            last=panel['classes']['broad.'+ext]
            require(sum(last.values())-sum(first.values())==sum(panel['added'].values()) and
                    last['2864']-first.get('2864',0)==sum(panel['added'].get(r['assembly'],0) for r in sources if r['class']=='2864'),'Panel count mismatch')
    require(all(m['inputs'][k]==deployment['inputs'][k] and m['added'][k]==deployment['added'][k] for k in m['added']),'Changed additions')
    for folder in ['guarded','omit']:
        meta=de.load(E/folder/'run.json')
        base=F/'omit' if folder=='omit' else E/'standard'
        require(meta['source']==digest(Path(guarded.__file__)) and meta['parent']==digest(base/'run.json')
            and meta['input']==digest(base/'assignments.tsv') and meta['audit']==digest(E/folder/'decisions.tsv'),'Incorrect guard provenance')
        for a,b in zip_longest(read(base/'assignments.tsv'),read(E/folder/'assignments.tsv')):
            require(a and b and a['id']==b['id'] and a['recovery_only']==b['recovery_only']
                    and all(not b[k] or a[k]==b[k] for k in de.RANKS) and
                    (a['channel']=='primary' or a==b),'Guarded assignment changed membership')
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        assess(d)
        expression(d)
        grade(d)
        require({p.name:digest(p) for p in d.iterdir()}=={p.name:digest(p) for p in (HERE/'scores').glob('*.tsv')},'Scores changed')
    print('Verified modes, membership, separate recovery, independent counts, fitted sets, BH adjustments and controlled effects.')
if __name__=='__main__':verify()
