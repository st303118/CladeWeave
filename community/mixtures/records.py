"""Pair one annotated spliced mRNA with an unambiguous complete CDS per locus."""
from collections import defaultdict
from pathlib import Path
import csv, gzip, re, hashlib, sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE.parents[1])]
from challenge import tr,rc
from search import require,digest,proteins

def source(root,e,kind):
    d=root/e['assembly']
    name=kind+'_from_genomic.fna.gz'
    end=e['url'].strip('/').split('/')[-1]+'_'+name
    expected=[s.split()[0] for s in (d/'md5checksums.txt').read_text().splitlines() if s.endswith(' ./'+end)]
    require([hashlib.md5((d/name).read_bytes()).hexdigest()]==expected,'Source changed '+end)
    return d/name

def locus(h):
    match=re.search(r'GeneID:(\d+)',h) or re.search(r'\[locus_tag=([^\]]+)\]',h)
    return match[1] if match else ''

def records(root,e):
    cds=defaultdict(list)
    for h,s in proteins(source(root,e,'cds')):
        a=re.search(r'\[protein_id=([^\]]+)\]',h)
        k=locus(h)
        if not a or not k or any(t in h for t in ('<','>','[partial','[pseudo','[exception','[transl_except')):continue
        if not re.fullmatch('ATG[ACGT]+',s) or len(s)%3 or not 300<=len(s)<=7500:continue
        aa=tr(s)
        if aa[-1]=='*' and '*' not in aa[:-1]:cds[k].append((s,a[1]))
    hits={}
    for h,s in proteins(source(root,e,'rna')):
        k=locus(h)
        if k not in cds or '[gbkey=mRNA]' not in h or not re.fullmatch('[ACGT]+',s) or len(s)>12000:continue
        found=[(c,acc) for c,acc in cds[k] if s.count(c)==1]
        if len({c for c,acc in found})!=1:continue
        c,acc=sorted(found)[0]
        lo=s.index(c)
        if k not in hits or len(hits[k][2])<len(s):
            hits[k]=(h.split()[0],acc,s,lo,lo+len(c))
    return hits

if __name__=='__main__':
    with open(sys.argv[1]) as f:
        for e in csv.DictReader(f,delimiter='\t'):
            if not (Path('inputs')/e['assembly']/'cds_from_genomic.fna.gz').exists():continue
            a=records(Path('inputs'),e)
            print(e['assembly'],e['organism'],len(a),sum(len(s)>j+i*0 and i>0 for _,_,s,i,j in a.values()),sum(max(i,len(s)-j)>=180 for _,_,s,i,j in a.values()),flush=True)
