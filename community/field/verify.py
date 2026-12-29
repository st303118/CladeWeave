"""Offline verification from archived query-level calls, counts, tests and provenance."""
import tempfile
from evaluate_field import *
from field_report import render
from refit import subset

def verify():
    hashes=de.load(HERE/'checksums.json')
    for key,h in hashes.items():
        require(digest(HERE/key)==h,'Changed file '+key)
    for key,h in de.load(L/'checksums.json').items():
        require(digest(L/key)==h,'Changed lineage input '+key)
    require(len(set(r['id'] for r in truth()))==5760,'Control count')
    q=de.load(BASE/'draw.json')
    require(digest(BASE/'truth.tsv')==q['truth.tsv'],'Source truth')
    for name in ['ocean','omit','diverse','intact','minus']:
        folder=E/name
        rows=unique(folder/'assignments.tsv')
        run=de.load(folder/'run.json')
        require(Counter(r['channel'] for r in rows.values())==run['channels'],'Channel counts')
        for rank in de.RANKS:
            require(Counter(r[rank] or 'unassigned' for r in rows.values())==run['ranks'][rank],'Rank counts')
        if name in ('minus','omit'):
            require(not any(r['class'] in PLAN['exclude_class'] for r in rows.values()),'Omitted class reported')
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp)
        for name in ['ocean','omit']:
            labels=subset(name,root/name)
            for j in '12':
                for rank in PLAN['ranks']:
                    for mode in ['focal','exploratory']:
                        ids={r['id']:r for r in read(labels/j/'assignments.tsv')}
                        target=PLAN['focal'][rank] if mode=='focal' else None
                        table=list(de.labels(labels/j,rank,mode,target))
                        require(len(ids)==len(table),'Label count')
                        for key,channel,group in table:
                            r=ids[key]
                            expected=r[rank] if target in (None,r[rank]) else ''
                            require(r['channel']==channel and group==expected and
                                    (not group or channel=='primary'),'Eligibility mismatch')
        scores=root/'scores'
        evaluate(scores)
        require({p.name for p in scores.iterdir()}=={p.name for p in (HERE/'scores').glob('*.tsv')},'Score inventory')
        for p in scores.iterdir():
            require(digest(p)==digest(HERE/'scores'/p.name),'Score mismatch '+p.name)
        require((HERE/'report.html').read_text()==render(scores),'Report mismatch')
    print('Verified field records, class removal, mode agreement, recovery exclusion, model inputs, BH adjustments and signed calls.')
if __name__=='__main__':verify()
