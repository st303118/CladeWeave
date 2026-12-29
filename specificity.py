"""Screen species candidates against the entire panel, including unreported alignments."""
from collections import Counter
from itertools import zip_longest
import csv
import re
from envrna import sequences
from search import require,digest
import origin

VERSION='0.7.0-dev'
K=31
N=9
RC=str.maketrans('ACGT','TGCA')

def reverse(s):
    return s.translate(RC)[::-1]

def tiles(s):
    """Nine spaced, strand-invariant tests. Skip repeated or low complexity words."""
    if len(s)<300 or re.search('[^ACGT]',s):
        return []
    s=min(s,reverse(s))
    out=[]
    for j in range(N):
        i=(2*j+1)*len(s)//(2*N)-K//2
        w=s[i:i+K]
        if len({w[k:k+3] for k in range(K-2)})<12:continue
        if sum(s.find(a)!=-1 for a in (w,reverse(w)))!=1 or s.find(w)!=s.rfind(w):continue
        out.append((j//3,w))
    return out

def memberships(refs,words):
    """Keep only query words in memory. Each strand addresses the same taxon set."""
    index={}
    for w in words:
        bucket=index.setdefault(w,set())
        index[reverse(w)]=bucket
    if index:
        for tax,s in refs:
            for i in range(len(s)-K+1):
                w=s[i:i+K]
                if w in index:
                    index[w].add(tax)
    return index

def screen(r):
    if r['channel']!='primary' or r['expanded']==origin.UNKNOWN:
        return r['channel']+'_review'
    if not r['species_taxid']:return r['species_reason']
    if int(r['length_nt'])<300:return 'short'
    if float(r['identity'])<.998:return 'divergent'
    if float(r['coverage'])<.95:return 'partial_alignment'
    return ''

def assess(tax,windows,index):
    thirds=Counter()
    rival=0
    for pos,w in windows:
        support=index[w]
        if len(support)==1:
            if tax in support:thirds[pos]+=1
            else:rival+=1
    n=sum(thirds.values())
    if rival:reason='rival_window'
    elif n<4 or len(thirds)!=3:reason='insufficient_markers'
    else:reason='panel_supported'
    return reason,n,len(thirds),rival

def validate(profile,meta,fasta,anchors,reference,species):
    for key,path in [('fasta',fasta),('anchors',anchors/'receipt.json'),('reference',reference),('species',species)]:
        require(digest(path)==meta['inputs'][key],'Mismatched '+key)
    lookup,refs=origin.species_panel(anchors,fasta,reference,species)
    def stream():
        for i,(k,s) in enumerate(sequences(reference),1):
            name,t,n=refs['N'+str(i)]
            require(k==name and n==len(s),'Species reference order')
            yield t,s
    audit={}
    pending={}
    with (profile/'catalog.tsv').open() as f:
        rows=csv.DictReader(f,delimiter='\t')
        for r,seq in zip_longest(rows,sequences(fasta)):
            require(r and seq and seq[0]==r['transcript_id'] and len(seq[1])==int(r['length_nt']),'Wrong query')
            if r['channel']!='primary' or not r['species_taxid']:continue
            tax=int(r['species_taxid'])
            require(lookup[tax]['lineage']==r['expanded'] and r['species_reason']=='species_candidate','Lineage conflict')
            k=seq[0]
            require(k not in audit,'Duplicate candidate')
            genus=lookup[tax]['genus']
            audit[k]=(genus,screen(r),0,0,0)
            if not screen(r):pending[k]=(tax,tiles(seq[1]))
    index=memberships(stream(),(w for tax,windows in pending.values() for _,w in windows))
    for k,(tax,windows) in pending.items():
        audit[k]=(audit[k][0],*assess(tax,windows,index))
    return audit
