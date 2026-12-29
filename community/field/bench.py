"""Prepare the two higher ranks, preserving unreported ranks and complete matrices."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
L=HERE.parent/'lineage'
sys.path.insert(0,str(L))
import compare as c
from compare import de, require, digest, read, staging, write_tsv
PLAN=de.load(HERE/'protocol.json')
BASE=L/'evidence'
def origins(tax):
    tree=de.Tree(tax)
    with_tax=[]
    for r in read(L/'sources.tsv'):
        require(str(tree.ancestor(r['taxid'],'class'))==r['class'],'Check taxonomy version')
        with_tax.append([r['assembly'],r['taxid'],tree.label(int(r['taxid'])),r['class'],
                         *[str(tree.ancestor(r['taxid'],k) or '') for k in PLAN['ranks']]])
    write_tsv(HERE/'origins.tsv',['assembly','taxid','lineage','class',*PLAN['ranks']],with_tax)

def truth():
    sources={r['assembly']:r for r in read(HERE/'origins.tsv')}
    for r in read(BASE/'truth.tsv'):
        o=sources[r['assembly']]
        require((r['taxid'],r['class'])==(o['taxid'],o['class']),'Assembly mismatch')
        yield dict(r,**o)

def prepare(assigned,dest):
    rows=list(read(assigned))
    labels=list(truth())
    require([r['id'] for r in rows]==[r['id'] for r in labels] and len({r['id'] for r in labels})==5760,'Mismatch')
    with staging(dest) as tmp:
        for j in '12':
            d=tmp/j
            d.mkdir()
            use=[i for i,r in enumerate(labels) if r['trial']==j]
            require(len(use)==2880,'Bad input')
            write_tsv(d/'assignments.tsv',de.FIELDS,(rows[i].values() for i in use))
            de.save(d/'run.json',dict(version=de.VERSION,output=digest(d/'assignments.tsv'),queries=len(use),
                    parent=digest(assigned),fasta=de.load(BASE/'draw.json')[j+'/pool.fa']))
            for rank in PLAN['ranks']:
                write_tsv(d/(rank+'.tsv'),['id','channel','group'],([labels[i]['id'],'primary',labels[i][rank]] for i in use))
                list(de.labels(d,rank,'focal',PLAN['focal'][rank]))
                list(de.labels(d,rank,'exploratory',None))

if __name__=='__main__':
    action=sys.argv[1]
    args=list(map(Path,sys.argv[2:]))
    if action=='origins':origins(*args)
    elif action=='prepare':prepare(*args)
    elif action=='fit':
        c.PLAN=PLAN
        c.run(args[0],args[1],args[2],int(sys.argv[5]))
    else:raise ValueError(action)
