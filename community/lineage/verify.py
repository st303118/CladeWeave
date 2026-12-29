"""Offline checks of taxonomic membership, simulated truth, tests and adjustments."""
import tempfile
from evaluate_lineage import *
from lineage_review import shares
import runpy

def check():
    for key,h in de.load(HERE9/'checksums.json').items():
        path=HERE9/key
        require(digest(path)==h,'Changed file '+key)
    d=HERE9/'evidence'
    with tempfile.TemporaryDirectory() as t:
        path=Path(t)
        recount(d,path)
        for f in path.iterdir():require(digest(f)==digest(HERE9/'scores'/f.name),'Incorrect score '+f.name)
        parts=path/'split'
        runpy.run_path(str(HERE9/'replay.py'))['split'](d,parts)
        actual=[]
        for j,rank,mode in itertools.product('12',PLAN['ranks'],('focal','exploratory')):
            data=d/'sim'/j
            _,delta=shares(parts/j,data/'samples.tsv',data/'NumReads.tsv',rank,mode,PLAN['focal'][rank] if mode=='focal' else None)
            actual.extend([[j,mode,*map(str,r)] for r in delta])
        require(sorted(actual)==sorted(list(r.values()) for r in read(d/'subgroups.tsv')),'Subgroup shares changed')
    print('Verified the two query sets, 60 libraries, assignments, recovery exclusions, 18 analyses, focal refits and BH adjustments.')

if __name__=='__main__':check()
