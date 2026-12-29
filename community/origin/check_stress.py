"""Independently recount stress tests and verify the adjusted probabilities in every family."""
from inputs_public import *
from envrna import write_tsv
from search import staging
from collections import defaultdict,Counter
from statistics import median
from math import isclose
import json

def families(path,fields):
    groups=defaultdict(dict)
    for r in read(path):
        key=tuple(r[k] for k in fields)
        require(r['id'] not in groups[key],'Repeated estimate')
        groups[key][r['id']]=r
    for group,entries in groups.items():
        rows=sorted(entries.values(),key=lambda r:float(r['p']))
        prev=1.
        for k in range(len(rows),0,-1):
            r=rows[k-1]
            p=float(r['p'])
            require(0<=p<=1,'Invalid p-value')
            prev=min(prev,p*len(rows)/k)
            require(isclose(prev,float(r['padj']),abs_tol=1e-13,rel_tol=1e-10),'BH check failed')
    return groups

def check(de,stress,results,out):
    a=families(de/'tests.tsv',['group','panel','mask','trial','condition'])
    b=families(stress/'stress_tests.tsv',['panel','contrast'])
    require(len(a)==64 and len(b)==10,'Missing tests')
    labels={r['id']:r for r in read(stress/'labels.tsv')}
    source={r['id']:r for r in read(results/'predictions.tsv') if r['sample'] in ('common','rare','absent')}
    require(len(labels)==7000 and set(labels)==set(source) and all(
        all(source[k][j]==v for j,v in row.items()) for k,row in labels.items()),'Labels changed')
    plant={r['id']:r for r in read(stress/'planted.tsv')}
    expected={k for k,r in plant.items() if int(r['lfc'])}
    require(len(expected)==204 and all(labels[k]['group']=='Rhodophyta' for k in expected),'Planted effects')
    quant={r['id']:r for r in read(stress/'NumReads.tsv')}
    maps=list(read(stress/'mapping.tsv'))
    require(len(maps)==18 and set(quant)==set(plant)==set(labels),'Inputs')
    for row in maps:
        j=row['library']
        require(sum(int(r[j]) for r in plant.values())==int(row['simulated']) and
                abs(sum(float(r[j]) for r in quant.values())-float(row['estimated']))<.05,'Fragment counts')
    tests=[]
    for (g,c),entries in b.items():
        sel={'red':('primary','Rhodophyta'),'true_red':('group','Rhodophyta'),
             'costatum':('species_taxid','2843'),'dohrnii':('species_taxid','267566'),'true_dohrnii':('taxid','267566')}
        col,v=sel[g]
        require(set(entries)=={k for k,r in labels.items() if r[col]==v},'Wrong target set')
        require(all(r['taxid']==labels[k]['taxid'] and int(r['red_effect'])==(int(plant[k]['lfc']) if c=='response' else 0)
                    for k,r in entries.items()),'Origin mismatch')
        sig={k for k,r in entries.items() if float(r['padj'])<.05}
        changed=expected if c=='response' and g in ('red','true_red') else set()
        spill={k for k in sig if labels[k]['taxid']=='267567'}
        other=sig-changed-spill
        tests.append([g,c,len(entries),len(changed),len(set(entries)&changed),len(sig),len(sig&changed),
                      len(spill),len(other),sum(float(entries[k]['log2FC'])<0 for k in other)])
    with staging(out) as d:
        write_tsv(d/'stress.tsv','group contrast tested planted retained significant true_change wrong_species unchanged negative_unchanged'.split(),tests)
        (d/'checks.json').write_text(json.dumps(dict(
           test_families=len(a)+len(b),verified_BH_rows=sum(map(len,a.values()))+sum(map(len,b.values())),
           simulated=sum(int(r['simulated']) for r in maps),mapped=sum(int(r['mapped']) for r in maps),
           stress=digest(stress/'stress_tests.tsv'),tests=digest(de/'tests.tsv')),indent=2))
if __name__=='__main__':check(*map(Path,sys.argv[1:]))
