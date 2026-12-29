"""Run the post-validation missing-species stress test and statistical calibration."""
from replay import run, PY, P
from inputs_public import *
from envrna import write_tsv
from search import staging
from fractions import Fraction
from statistics import mean
from math import sqrt
import json,os,argparse

def monte_carlo_se(values):
    """Replay the archive's Python 3.9 rounding of centered squared deviations."""
    n = len(values)
    center = mean(values)
    deviations = [x - center for x in values]
    correction = sum(map(Fraction, deviations)) ** 2 / n
    squared = sum(Fraction(x ** 2) for x in deviations)
    return sqrt(float((squared - correction) / (n - 1))) / sqrt(n)


def calibration_input(results,file):
    rows=[r for r in read(results/'predictions.tsv') if r['sample']=='expression']
    require(len(rows)==1200 and not file.exists(),'Calibration inputs')
    write_tsv(file,'id taxid channel red diatom'.split(),([r['id'],r['taxid'],r['channel'],
        int(r['primary']=='Rhodophyta'),int(r['species_taxid']=='2843')] for r in rows))

def summary(cal,dest):
    rows=list(read(cal))
    require(len(rows)==400,'Incomplete model follow-up')
    ans=[]
    for group in ('red','diatom'):
        for test in ('shift','response'):
            subset=[r for r in rows if r['group']==group and r['test']==test]
            require(len(subset)==100 and {int(r['trial']) for r in subset}==set(range(1,101)),'Missing trial')
            vals=[]
            for r in subset:
                v={k:int(r[k]) for k in ('planted','retained','called','true','false','wrong_sign')}
                require(v['true']<=v['retained']<=v['planted'] and v['called']==v['true']+v['false'],'Arithmetic')
                vals.append(v['false']/max(v['called'],1))
                require(abs(vals[-1]-float(r['fdp']))<1e-10,'FDP disagreement')
            n=lambda k:sum(int(v[k]) for v in subset)
            ans.append([group,test,100,sum(a>0 for a in vals),mean(vals),monte_carlo_se(vals),
                        n('planted'),n('retained'),n('true'),n('false'),n('wrong_sign'),
                        n('true')/n('planted') if n('planted') else '',n('true')/n('retained') if n('retained') else ''])
    write_tsv(dest,'group test trials trials_with_false_calls mean_FDP Monte_Carlo_SE planted retained correct false wrong_sign recall conditional_recall'.split(),ans)

def follow(out,threads):
    if threads<5:raise ValueError('At least 5 CPUs')
    os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    d=out/'stress'
    run(*PY,P/'stress.py',out/'blind',out/'results',d)
    run('Rscript','--vanilla',P/'stress.R','generate',cwd=d)
    run(*PY,P/'stress.py',str(min(6,threads//4)),cwd=d)
    run('Rscript','--vanilla',P/'stress.R','fit',cwd=d)
    run(*PY,P/'check_stress.py',out/'de',d,out/'results',out/'checked')
    cal=out/'cal'
    cal.mkdir()
    calibration_input(out/'results',cal/'calibration_input.tsv')
    run('Rscript','--vanilla',P/'calibration.R','calibration_input.tsv',str(min(12,threads)),cwd=cal)
    summary(cal/'calibration.tsv',cal/'summary.tsv')
    cross=out/'comparison'
    cross.mkdir()
    run('Rscript','--vanilla',P/'model_check.R',cal/'calibration_input.tsv',d,str(min(12,threads)),cwd=cross)
    run(*PY,P/'method_metrics.py',cross,d,out/'paired_metrics')

if __name__=='__main__':
    app=argparse.ArgumentParser(description=__doc__)
    app.add_argument('--out',required=True,type=lambda s:Path(s).resolve())
    app.add_argument('--threads',type=int,default=8)
    follow(**vars(app.parse_args()))
