"""Recalculate order and phylum results from complete library estimates."""
from evaluate_field import *
import argparse
def subset(panel,work):
    seq={r['id']:r for r in truth()}
    natural=unique(E/'labels.tsv')
    _,ctrl=calls(panel,natural,seq)
    work.mkdir(parents=True)
    path=work/'controls.tsv'
    write(path,list(ctrl.values()))
    prepare(path,work/'sets')
    return work/'sets'

def refit(work,threads):
    c.PLAN=PLAN
    for panel in ('ocean','omit'):
        inputs=subset(panel,work/panel)
        out=work/panel/'models'
        c.run(inputs,BASE/'sim',out,threads)
        for folder in out.iterdir():
            expected=E/('ocean' if folder.name.endswith('_known') else panel)/'models'/folder.name
            require(digest(folder/'fit/groups.tsv')==digest(expected/'groups.tsv'),'Group changes')
            def lookup(path):
                d={}
                for r in read(path/'de.tsv'):
                    k=tuple(r[x] for x in ('id','taxid','method','contrast','baseline','rank'))
                    require(k not in d,'Duplicate test')
                    d[k]=r
                return d
            a,b=lookup(folder),lookup(expected)
            require(a.keys()==b.keys(),'DE rows')
            for k,r in a.items():
                require(b[k]['significant']==r['significant'],'Decision changed')
                for col in ['p','log2FoldChange','within_group_bh','report_bh']:
                    v,w=b[k][col],r[col]
                    require(v==w or math.isclose(float(v),float(w),rel_tol=1e-7,abs_tol=1e-11),'Numerical difference')
            print(folder.name,'matched')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',required=True,type=Path)
    p.add_argument('--threads',type=int,default=8)
    refit(**vars(p.parse_args()))
