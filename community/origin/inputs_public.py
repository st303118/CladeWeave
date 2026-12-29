"""Verified source sequences for the public lineage and species challenges."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'mixtures'))
from records import records, source, locus, tr, rc, require, proteins, digest
sys.path.insert(0,str(HERE))
import csv,re

def read(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')

def coding(root,e):
    for h,s in proteins(source(root,e,'cds')):
        m=re.search(r'\[protein_id=([^\]]+)\]',h)
        k=locus(h)
        if not k or not m or any(x in h for x in ('<','>','[partial','[pseudo','[exception','[transl_except')):continue
        if not re.fullmatch('ATG[ACGT]+',s) or len(s)%3 or not 300<=len(s)<=7500:continue
        aa=tr(s)
        if aa[-1]=='*' and '*' not in aa[:-1]:
            yield k,h.split()[0],m[1],s,aa[:-1]

def view(root,e):
    if e['kind']=='rna':return records(root,e)
    require(e['kind']=='cds','Unknown source type')
    return {k:(name,acc,s,0,len(s)) for k,name,acc,s,_ in coding(root,e)}
