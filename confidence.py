"""Decide lineage evidence independently of the focal target and expression."""
from dataclasses import dataclass
from collections import Counter

from search import require
from envrna import RESERVED,read_text

TIERS=('corroborated','supported','tentative','unresolved')
NT_FIELDS=('state accession taxid group_window identity coverage aligned score strand '
           'query_start query_end hits window_size').split()


@dataclass(frozen=True)
class Alignment:
    accession:str
    taxid:int
    lo:int
    hi:int
    length:int
    strand:str
    score:int
    matches:int
    span:int

    @property
    def identity(self):
        return self.matches/self.span

    @property
    def coverage(self):
        return (self.hi-self.lo)/self.length


def references(path,tree,expected):
    refs={}
    groups=Counter()
    with read_text(path/'reference.tsv.gz') as f:
        for i,line in enumerate(f,1):
            key,name,tax,length=line.strip().split('\t')
            require(key==f'N{i}' and int(length)>0 and int(tax)>0,'Invalid nucleotide map')
            refs[key]=(name,int(tax),int(length))
            groups[tree.label(int(tax)) or 'outside_map']+=1
    require(len(refs)==expected and len(set(groups)-{'outside_map'})>=2,
            'Nucleotide panel requires at least two mapped reporting groups')
    return refs,groups


def alignment(row,refs):
    require(len(row)>=12 and row[4] in ('+','-') and row[5] in refs,'Invalid PAF subject')
    name,tid,ref_len=refs[row[5]]
    length,start,end=map(int,row[1:4])
    slen,left,right,n,span,mq=map(int,row[6:12])
    scores=[int(tag[5:]) for tag in row[12:] if tag.startswith('AS:i:')]
    require(0<=start<end<=length and 0<=left<right<=slen==ref_len and
            0<=n<=min(end-start,right-left) and 0<span and n<=span and
            0<=mq<=255 and len(scores)==1,'Invalid PAF coordinates, score or counts')
    return Alignment(name,tid,start,end,length,row[4],scores[0],n,span)


def dna(hits,tree):
    if not hits:return 'no_hit',dict(state='no_alignment'),None
    hits=sorted(hits,key=lambda x:(-x.score,-x.coverage,-x.identity,x.accession,x.lo))
    b=hits[0]
    # Treat a second substantial local segment as competing evidence even if it
    # does not fall in the relative score window of the strongest alignment.
    near=[h for h in hits if h.score*10>=9*b.score or h==b or
          (h.hi-h.lo>=100 and h.identity>=.80 and h.score>=100)]
    labels={tree.label(h.taxid) for h in near}
    groups=labels-{None}
    def adequate(h):return h.hi-h.lo>=100 and h.identity>=.80 and h.coverage>=.5 and h.score>=100
    if len(hits)>=101:call,state='mixed','reporting_limit'
    elif len(groups)>1:call,state='mixed','competing_groups'
    elif not adequate(b):call,state='unresolved','limited_alignment'
    elif None in labels:call,state='unresolved','outside_group_map'
    elif any(not adequate(h) for h in near if h.score==b.score):
        call,state='unresolved','weak_tie'
    else:call,state=next(iter(groups)),'consistent_group'
    info=dict(state=state,accession=b.accession,taxid=b.taxid,
              group_window=';'.join(sorted(groups)),identity=f'{b.identity:.6f}',
              coverage=f'{b.coverage:.6f}',aligned=b.hi-b.lo,score=b.score,
              strand=b.strand,query_start=b.lo+1,query_end=b.hi,hits=len(hits),window_size=len(near))
    return call,info,b


def decide(protein,info,nuc,details,best,tree):
    """Return a candidate, ordinal tier and reason. Only the upper two enter profiles."""
    pc=None if protein in RESERVED else protein
    nc=None if nuc in RESERVED else nuc
    if protein=='mixed' or nuc=='mixed':
        return '', 'unresolved','competing_hits'
    if pc and nc and pc!=nc:
        return '', 'unresolved','between_sources'
    group=pc or nc
    if not group:return '', 'unresolved','insufficient_evidence'
    if info['reason'] in ('taxid_not_in_tree','outside_group_map','short_tied_hit') or details['state'] in ('outside_group_map','weak_tie'):
        return '', 'unresolved','unclassified_competitor'
    # A weaker source with a different group is still a warning.
    for window in (info.get('near_groups',''),details.get('group_window','')):
        if window and set(window.split(';'))!={group}:
            return '', 'unresolved','discordant_partial_match'
    aa_strong=nt_strong=False
    if pc:
        aa=int(info['aligned_aa'])
        pid=float(info['pident'])
        x,y=sorted([int(info['query_start']),int(info['query_end'])])
        genera={g for t in info['taxids'].split(';') for g in tree.path(int(t)) if g in tree.genera}
        aa_strong=(aa>=60 and float(info['query_coverage'])>=.60 and
                   (pid>=50 or (len(genera)>=2 and pid>=40)))
    if nc:
        nt_strong=best.hi-best.lo>=150 and best.identity>=.85 and best.coverage>=.65
    if pc and nc:
        overlap=max(0,min(best.hi,y)-max(best.lo,x-1))
        if 2*overlap<min(best.hi-best.lo,y-x+1):
            return group,'tentative','disjoint_segments'
        if nt_strong and aa_strong and not int(info['compartment_keyword']):
            return group,'corroborated','both_strong'
        return group,'supported','concordant'
    if nt_strong:return group,'supported','nucleotide_only'
    if aa_strong:return group,'supported','protein_only'
    return group,'tentative','limited_single_source'
