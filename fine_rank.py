"""Resolve fine ranks from paired primary evidence, preserving unresolved and recovery channels."""
import argparse
from pathlib import Path
from collections import Counter
from itertools import zip_longest
import math
import rank_evidence as evidence
from lineage_de import digest,require
import lineage_de as de
VERSION='0.11.0-dev'
# For multi-genus consensus use modestly lower identity thresholds only on long, well-covered alignments.
LIMITS={'family':(.84,75), 'order':(.82,68), 'class':(.80,60), 'phylum':(.80,55)}
SINGLE={'family':(.91,86),'order':(.87,78),'class':(.82,68),'phylum':(.80,60)}

def taxa(s):
    return set(map(int,s.split(';'))) if s else set()

def call(row,ev,tree):
    """An older protein hit can be superseded. No nucleotide competitor is discarded."""
    require(row['id']==ev['id'],'Changed order')
    a,b,u,v=[taxa(ev[k]) for k in ('base_aa','new_aa','base_nt','new_nt')]
    require(a|b|u|v==taxa(row['competitors']),'Competitive set mismatch')
    r=dict(row)
    if row['channel']!='primary':
        require(not any(row[k] for k in de.RANKS),'Nonprimary rank')
        return r,[],row['channel']
    require(not row['recovery_only'] and row['lineage']!='unresolved','Invalid channel')
    nt=float(row['dna_identity'])
    aa=float(row['protein_percent'])
    qa=float(ev['aa_coverage'] or 0)
    length=int(ev['aa_length'] or 0)
    left=float(ev['base_score'] or 0)
    right=float(ev['new_score'] or 0)
    require(0<=nt<=1 and 0<=aa<=100 and 0<=qa<=1 and length>=0 and
            all(math.isfinite(x) and x>=0 for x in [left,right]),'Invalid evidence')
    if nt==0 and aa==0:
        require(not any(row[k] for k in de.RANKS),'Blocked assignment')
        return r,[],'blocked'
    require(all(tree.label(t)==row['lineage'] for t in a|b|u|v),'Broad conflict')
    if aa:
        require(b and ev['protein_call']==row['lineage'] and float(ev['aa_identity'])==aa and
                length>=70 and qa>=.65 and 0<=float(ev['aa_evalue'])<=1e-15,'Protein mismatch')
    if nt:require(v and float(ev['new_nt_coverage'])>=.70 and int(ev['new_nt_length'])>=180,'DNA mismatch')
    # The larger panel must be a verified extension, in the same calibrated search.
    long=qa>=.75 and length>=110
    supersede=bool(a and b and long and aa>=70 and right>0 and 0<left<.75*right)
    pool=(set() if supersede else a)|b|u|v
    require(pool,'Missing competitors')
    dropped=sorted(a-pool)
    genera={tree.ancestor(t,'genus') for t in pool}
    independent=len(genera-{None})>=2 and None not in genera
    blocked=False
    for k in reversed(de.RANKS):
        anc={tree.ancestor(t,k) for t in pool}
        if anc=={None}:
            r[k],r[k+'_reason']='','rank_missing'
            continue
        reason=None
        if blocked:reason='parent_withheld'
        elif None in anc:reason='rank_missing'
        elif len(anc)!=1:reason='competing_taxa'
        elif k=='genus':
            # A single conserved protein is insufficient, even at 100% identity.
            dna=nt>=.97 and int(ev['new_nt_length'])>=300
            both=nt>=.93 and aa>=92 and long and bool(b & v)
            if not (dna or both):reason='limited_similarity'
            else:basis='both' if both else 'dna'
        else:
            x,y=LIMITS[k] if independent and long else SINGLE[k]
            if nt<x and aa<y:reason='limited_similarity'
            else:basis='both' if nt>=x and aa>=y else 'dna' if nt>=x else 'protein'
        if reason:
            blocked=True
            r[k],r[k+'_reason']='',reason
        else:r[k],r[k+'_reason']=str(next(iter(anc))),basis
    return r,dropped,'superseded' if dropped else 'consensus'

def search_key(run):
    # Thread counts are part of the recorded command and must match too.
    return (run['version'],run['code'],run['min_aligned_aa'],run['min_query_coverage'],
            tuple(run['search'][k] for k in ['version','engine_sha256','command','fields','kind']),
            tuple(run['nt_search'][k] for k in ['version','engine','options','schema','threads']))

def validate_extension(classification,m,certificate):
    import panel_check
    c=de.load(certificate)
    path=classification/'profile/origin.json'
    require(c['source']==digest(Path(panel_check.__file__)) and m['profile']==digest(path)
            and m['source']==digest(Path(de.__file__)),'Changed certificate, assignment source or profile')
    profile=de.load(path)
    settings=[]
    for side,key in [('base','base'),('broad','expanded')]:
        f=classification/side/'run.json'
        run=de.load(f)
        settings.append(search_key(run))
        require(digest(f)==profile['inputs'][side] and run['input_sha256']['fasta']==m['fasta'] and
                run['db']['source_sha256']==c['arms']['faa'][key] and
                run['nt_search']['reference']==c['arms']['fna'][key],'Wrong reference pair or queries')
    require(settings[0]==settings[1],'Different search settings or code')
    for suffix in ('faa','fna'):
        arm=c['arms'][suffix]
        require(arm['expanded_count']>arm['parent_count']>0,'Invalid extension')

def apply(assignments,split,taxonomy,out,classification,certificate,groups=de.DEFAULT_GROUPS):
    m=de.load(assignments/'run.json')
    signature=digest(certificate)
    validate_extension(classification,m,certificate)
    j=de.load(split/'run.json')
    f=split/'evidence.tsv'
    require(j['source']==digest(Path(evidence.__file__)) and j['parent']==digest(assignments/'run.json')
            and j['output']==digest(f),'Evidence mismatch')
    ids={k:digest(p) for k,p in [('nodes',taxonomy/'nodes.dmp'),('merged',taxonomy/'merged.dmp'),('groups',groups)]}
    require(m['taxonomy']==ids,'Taxonomy mismatch')
    tree=de.Tree(taxonomy,groups)
    cache={}
    class Cache:
        def ancestor(self,t,k):
            if t not in cache:cache[t]=[tree.label(t),*[tree.ancestor(t,g) or '' for g in de.RANKS]]
            return cache[t][1+de.RANKS.index(k)] or None
        def label(self,t):
            self.ancestor(t,'genus')
            return cache[t][0]
    snapshot=Cache()
    with de.staging(out) as tmp:
        counts={k:Counter() for k in de.RANKS}
        import csv
        with (tmp/'decisions.tsv').open('w',newline='') as dest:
            audit=csv.writer(dest,delimiter='\t',lineterminator='\n')
            audit.writerow(['id','basis','superseded_taxids',*['old_'+k for k in de.RANKS]])
            def rows():
                for r,e,x in zip_longest(de.table(assignments/'assignments.tsv'),de.table(f),de.labels(assignments,'class','exploratory',None)):
                    require(r and e and x and list(e)==evidence.FIELDS and x[0]==r['id'],'Missing evidence')
                    new,removed,why=call(r,e,snapshot)
                    audit.writerow([r['id'],why,';'.join(map(str,removed)),*[r[k] for k in de.RANKS]])
                    for k in de.RANKS:counts[k][new[k] or 'unassigned']+=1
                    yield [new[k] for k in de.FIELDS]
            de.write_tsv(tmp/'assignments.tsv',de.FIELDS,rows())
        de.write_tsv(tmp/'ancestors.tsv',['taxid','lineage',*de.RANKS],([t,*cache[t]] for t in sorted(cache)))
        require(j['output']==digest(f) and j['parent']==digest(assignments/'run.json') and
                digest(assignments/'assignments.tsv')==m['output'],'Input changed')
        validate_extension(classification,m,certificate)
        require(digest(certificate)==signature,'Changed certificate')
        de.save(tmp/'run.json',dict(extension=signature,version=de.VERSION,policy=VERSION,source=digest(Path(__file__)),parent=j['parent'],
            split=digest(split/'run.json'),taxonomy=ids,queries=m['queries'],channels=m['channels'],fasta=m['fasta'],
            ranks=counts,output=digest(tmp/'assignments.tsv'),audit=digest(tmp/'decisions.tsv'),ancestors=digest(tmp/'ancestors.tsv')))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['assignments','split','taxonomy','out','classification','certificate']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--groups',type=Path,default=de.DEFAULT_GROUPS)
    apply(**vars(p.parse_args()))
