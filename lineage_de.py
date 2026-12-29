"""Assign taxonomic ranks and test relative expression within a lineage."""
import argparse
import csv
import hashlib
import json
import math
import struct
import subprocess
import sys
from pathlib import Path
from functools import lru_cache
from itertools import zip_longest
from collections import Counter, defaultdict
import confidence
import nucleotide
import sample_design
import transfer
from envrna import write_tsv, read_text, sequences
from search import require, digest, staging
from taxonomy import Taxonomy, DEFAULT_GROUPS

VERSION='0.9.0-dev'
# DNA identity, protein identity. Every competing hit must resolve to the same rank.
LIMITS={'genus':(.96,95), 'family':(.88,82), 'order':(.84,72), 'class':(.80,60), 'phylum':(.80,55)}
MODEL=Path(__file__).with_name('lineage_fit.R')
RANKS=tuple(LIMITS)

def table(path, *, quoting=csv.QUOTE_MINIMAL):
    with read_text(path) as f:
        reader=csv.DictReader(f,delimiter='\t',quoting=quoting)
        require(reader.fieldnames and len(set(reader.fieldnames))==len(reader.fieldnames),'Invalid header')
        for r in reader:
            require(None not in r and None not in r.values(),'Ragged input')
            yield r

def load(path):
    return json.loads(path.read_text())

def save(path,record):
    path.write_text(json.dumps(record,sort_keys=True,indent=2)+'\n')

class Tree(Taxonomy):
    def __init__(self,folder,groups=DEFAULT_GROUPS):
        nodes=folder/'nodes.dmp'
        super().__init__(nodes,folder/'merged.dmp',groups)
        self.ranks={}
        with read_text(nodes) as f:
            for line in f:
                tax,_,rank,_=line.split('|',3)
                if rank.strip() in LIMITS:self.ranks[int(tax)]=rank.strip()

    @lru_cache(maxsize=100000)
    def ancestor(self,tax,rank):
        return next((t for t in self.path(int(tax)) if self.ranks.get(t)==rank),None)

def competitors(raw,refs):
    hits=[confidence.alignment(h,refs) for h in raw]
    if not hits:return set()
    high=max(h.score for h in hits)
    return {h.taxid for h in hits if h.score==high or h.score*10>=9*high or
            (h.hi-h.lo>=100 and h.identity>=.80 and h.score>=100)}

def rank_call(tree,taxa,rank,dna,protein):
    if not taxa:return '', 'no_evidence'
    ids={tree.ancestor(t,rank) for t in taxa}
    if None in ids:return '', 'rank_missing'
    if len(ids)!=1:return '', 'competing_taxa'
    nt,aa=LIMITS[rank]
    if dna<nt and protein<aa:return '', 'limited_similarity'
    return str(next(iter(ids))), ('both' if dna>=nt and protein>=aa else 'dna' if dna>=nt else 'protein')

def refine(row,first,broad,taxa,tree):
    channel=row['channel']
    group=row['expanded']
    require(channel in ('primary','coding','recovery_only','unresolved') and
            (channel=='primary')==(group!='unresolved') and
            (channel=='recovery_only')==bool(row['recovery_only']),'Channel mismatch')
    blocked=''
    if channel!='primary':blocked=channel
    elif any(r['info:nt_state']=='reporting_limit' for r in [first,broad]):blocked='saturated'
    elif first['call:combined'] not in ('unresolved',group) or any(tree.label(t)!=group for t in taxa):blocked='lineage_conflict'
    elif any(r['info:compartment_keyword']=='1' for r in [first,broad]):blocked='compartment_flag'
    dna=protein=0.
    if not blocked:
        if broad['info:nt_call']==group and float(broad['info:nt_coverage'])>=.70 and int(broad['info:nt_aligned'])>=180:
            dna=float(broad['info:nt_identity'])
        if (broad['info:protein_call']==group and float(broad['info:query_coverage'])>=.65
            and int(broad['info:aligned_aa'])>=70 and float(broad['info:evalue'])<=1e-15):
            protein=float(broad['info:pident'])
    result=[row['transcript_id'],channel,group,row['recovery_only'],';'.join(map(str,sorted(taxa))),dna,protein]
    for rank in RANKS:
        result.extend(('',blocked) if blocked else rank_call(tree,taxa,rank,dna,protein))
    return result

FIELDS='id channel lineage recovery_only competitors dna_identity protein_percent'.split()+[k for rank in RANKS for k in (rank,rank+'_reason')]

def assign(classification,taxonomy,out,groups=DEFAULT_GROUPS):
    profile=classification/'profile'
    m=load(profile/'origin.json')
    require(m['outputs']['catalog.tsv']==digest(profile/'catalog.tsv'),'Profile identity mismatch')
    ids={k:digest(p) for k,p in [('nodes',taxonomy/'nodes.dmp'),('merged',taxonomy/'merged.dmp'),('groups',groups)]}
    tree=Tree(taxonomy,groups)
    searches=[]
    streams=[]
    for name in ['base','broad']:
        arm=classification/name
        h,rec=transfer.verified(arm)
        require(h==m['inputs'][name] and all(rec['input_sha256'][k]==v for k,v in ids.items()) and
                m['inputs']['fasta']==rec['input_sha256']['fasta'],'Search, query or taxonomy mismatch')
        nt=arm/'nucleotide'
        ntmeta=nucleotide.verified(nt,m['inputs']['fasta'],rec['input_sha256']['nucleotide'])
        require(ntmeta==rec['nt_search'],'Nucleotide evidence changed')
        refs,_=confidence.references(nt,tree,ntmeta['sequences'])
        searches.append(rec)
        streams.append((refs,nucleotide.records(nt)))
    transfer.check_pair(*searches)
    counts={r:Counter() for r in RANKS}
    channels=Counter()
    def rows():
        entries=zip_longest(table(profile/'catalog.tsv'),transfer.paired(classification/'base',classification/'broad'),*(s[1] for s in streams))
        for row,pair,*hits in entries:
            require(row and pair and all(hits),'Incomplete evidence')
            q=row['transcript_id']
            taxa=set()
            for rec,(key,length,raw),(refs,_) in zip(pair,hits,streams):
                require(q==key==rec['transcript_id'] and str(length)==row['length_nt']==rec['length_nt']
                        and len(raw)==int(rec['info:nt_hits'] or 0),'Inconsistent evidence order or size')
                taxa.update(competitors(raw,refs))
                taxa.update(int(t) for t in rec['info:taxids'].split(';') if t)
            require(row['expanded']==pair[1]['call:combined'] and row['original']==pair[0]['call:combined'],'Lineage mismatch')
            result=refine(row,*pair,taxa,tree)
            channels[row['channel']]+=1
            for r in RANKS:counts[r][result[FIELDS.index(r)] or 'unassigned']+=1
            yield result
    with staging(out) as tmp:
        f=tmp/'assignments.tsv'
        write_tsv(f,FIELDS,rows())
        require(sum(channels.values())==m['queries'],'Missing transcripts')
        save(tmp/'run.json',dict(version=VERSION,source=digest(Path(__file__)),profile=digest(profile/'origin.json'),
              fasta=m['inputs']['fasta'],taxonomy=ids,channels=channels,queries=m['queries'],ranks=counts,output=digest(f)))

def labels(assignments,rank,mode,taxid):
    require(rank in LIMITS and mode in ('focal','exploratory'),'Invalid rank or mode')
    require((mode=='focal')==(taxid is not None),'Supply --taxid only for focal analysis')
    if taxid is not None:require(str(taxid).isdigit() and int(taxid)>0,'Invalid target taxon')
    meta=load(assignments/'run.json')
    path=assignments/'assignments.tsv'
    require(meta['version']==VERSION and meta['output']==digest(path),'Rank assignments changed')
    seen=set()
    selected=0
    for r in table(path):
        require(list(r)==FIELDS and r['id'] and r['id'] not in seen,'Unmatched or duplicate ID')
        seen.add(r['id'])
        require(r['channel'] in ('primary','coding','recovery_only','unresolved') and
                bool(r['recovery_only'])==(r['channel']=='recovery_only'),'Invalid channel')
        for field in RANKS:
            if r[field]:
                require(r['channel']=='primary' and r['lineage']!='unresolved' and r[field].isdigit()
                        and int(r[field])>1 and r[field+'_reason'] in ('protein','dna','both'),'Invalid membership')
        g=r[rank] if mode=='exploratory' or str(taxid)==r[rank] else ''
        selected+=bool(g)
        yield r['id'],r['channel'],g
    require(len(seen)==meta['queries'],'Incomplete assignment list')
    require(selected or mode=='exploratory','No assignments to this focal taxon at the requested rank')

def adjust(rows):
    """Step-up BH on finite p values. Preserve filtered hypotheses as missing."""
    out=['NA']*len(rows)
    ok=[]
    for i,row in enumerate(rows):
        if row['p']=='NA':continue
        x=float(row['p'])
        require(0<=x<=1 and math.isfinite(float(row['lfc'])),'Invalid test')
        ok.append((x,i))
    ok.sort()
    upper=1.
    for j in reversed(range(len(ok))):
        p,i=ok[j]
        upper=min(upper,p*len(ok)/(j+1))
        out[i]=upper
    return out

def results(folder,mode,rank,out,baseline,contrasts=None):
    require(mode in ('focal','exploratory'),'Unknown mode')
    groups={r['group']:r for r in table(folder/'groups.tsv')}
    by=defaultdict(list)
    seen=set()
    for r in table(folder/'tests.tsv',quoting=csv.QUOTE_NONE):
        g=r['group']
        key=r['id'],r['contrast'],r['method']
        require(g in groups and groups[g]['fitted']=='1' and key not in seen,'Inconsistent fit')
        seen.add(key)
        by[(r['method'],r['contrast'])].append(r)
    sample_design.check_conditions([baseline,*{c for _,c in by}])
    if contrasts is not None:
        expected={(m,c) for m in ('QL','Wald') for c in contrasts} if any(
            g['fitted']=='1' for g in groups.values()) else set()
        require(by.keys()==expected,'Model contrasts or methods differ from the sample design')
    totals=[]
    def emit():
        for (method,contrast),block in sorted(by.items()):
            hit=finite=0
            for r,padj in zip(block,adjust(block)):
                if mode=='focal':
                    require((r['adj']=='NA' and padj=='NA') or (padj!='NA' and r['adj']!='NA' and
                      math.isclose(float(r['adj']),padj,rel_tol=1e-10,abs_tol=1e-15)),'Focal adjustment mismatch')
                sig=padj!='NA' and padj<.05
                hit+=sig
                finite+=padj!='NA'
                yield [r['id'],rank,r['group'],baseline,contrast,method,r['lfc'],r['p'],r['adj'],padj,int(sig)]
            totals.append([method,baseline,contrast,len(block),finite,hit])
    write_tsv(out/'de.tsv','id rank taxid baseline contrast method log2FoldChange p within_group_bh report_bh significant'.split(),emit())
    write_tsv(out/'summary.tsv','method baseline contrast eligible tested significant'.split(),totals)

def validate_matrices(names,features,counts,lengths):
    """Compare paired numeric profiles before rounding, independent of column order."""
    profiles={name:hashlib.sha256() for name in names}
    require(len(profiles)==len(names)>0 and features,'Missing features or duplicate sample columns')
    for path,is_length in [(counts,False),(lengths,True)]:
        remaining=set(features)
        with read_text(path) as handle:
            rows=csv.reader(handle,delimiter='\t',quoting=csv.QUOTE_NONE)
            header=next(rows,[])
            require(len(header)==len(names)+1 and header[0]=='id' and set(header[1:])==profiles.keys(),
                    f'Sample columns must match the sample sheet exactly in {path}')
            columns=[(name,profiles[name]) for name in header[1:]]
            for row in rows:
                require(len(row)==len(header) and row[0] in remaining,
                        f'Invalid row or duplicate transcript at {path} line {rows.line_num}')
                remaining.remove(row[0])
                for (name,profile),value in zip(columns,row[1:]):
                    try:
                        x=float(value)
                    except ValueError:
                        x=math.nan
                    if not math.isfinite(x) or not (x>0 if is_length else 0<=x<=2147483647):
                        raise ValueError(f'Invalid estimate for {name}, transcript {row[0]} in {path}')
                    # Equal numeric values must compare equal even for -0, 0.0 and 0e0.
                    profile.update(struct.pack('!d',x or 0.0))
        require(not remaining,f'Missing transcripts in {path}')
    seen={}
    for name,profile in profiles.items():
        key=profile.digest()
        require(key not in seen,f'Identical count and effective-length profiles for {seen.get(key)} and {name}. '
                'Review sample independence before fitting.')
        seen[key]=name


def fit(assignments,rank,mode,samples,counts,lengths,out,taxid=None,workers=1):
    require(workers>0,'Provide at least one worker')
    sheet_hash=digest(samples)
    rows=sample_design.read_samples(samples)
    baseline,*contrasts=sample_design.design(rows)
    paths={'counts':counts,'lengths':lengths,'assignments':assignments/'assignments.tsv',
           'rank_receipt':assignments/'run.json','model':MODEL,'driver':Path(__file__),
           'sample_design':sample_design.SOURCE}
    inputs={k:digest(v) for k,v in paths.items()}
    paths['samples']=samples
    inputs['samples']=sheet_hash
    with staging(out) as tmp:
        canonical=tmp/'samples.tsv'
        write_tsv(canonical,sample_design.FIELDS,([r['sample'],r['condition']] for r in rows))
        design_hash=digest(canonical)
        write_tsv(tmp/'labels.tsv',['id','channel','group'],labels(assignments,rank,mode,taxid))
        validate_matrices([r['sample'] for r in rows],{r['id'] for r in table(tmp/'labels.tsv')},counts,lengths)
        subprocess.run(['Rscript','--vanilla',MODEL,tmp/'labels.tsv',canonical,counts,lengths,tmp/'fit',str(workers)],check=True)
        results(tmp/'fit',mode,rank,tmp,baseline,contrasts)
        require(design_hash==digest(canonical) and inputs=={k:digest(v) for k,v in paths.items()},'Analysis input changed')
        save(tmp/'run.json',dict(version=VERSION,mode=mode,rank=rank,taxid=taxid,baseline=baseline,contrasts=contrasts,inputs=inputs,
              adjustment='across fitted groups by method and contrast' if mode=='exploratory' else 'within target by method and contrast',
              scope='relative transcript abundance within the assigned lineage, sensitive to species turnover',
              outputs={str(p.relative_to(tmp)):digest(p) for p in tmp.rglob('*') if p.is_file()}))

def matrices(samples,quant,out):
    """Collect one existing Salmon quant.sf per library, maintaining identical ID and length sets."""
    sheet_hash=digest(samples)
    names=[r['sample'] for r in sample_design.read_samples(samples)]
    paths={name:quant/name/'quant.sf' for name in names}
    identities={}
    contents={}
    files={}
    for name,source in paths.items():
        require(source.is_file(),f'Missing quant.sf for sample {name}')
        stat=source.stat()
        key=stat.st_dev,stat.st_ino
        require(key not in identities,f'Reused quant.sf for samples {identities.get(key)} and {name}')
        identities[key]=name
        h=digest(source)
        require(h not in contents,f'Duplicate quant.sf contents for samples {contents.get(h)} and {name}')
        contents[h]=name
        files[name]=h
    ref={}
    columns=[]
    for name,source in paths.items():
        col={}
        for r in table(source):
            k=r['Name']
            require(k and k not in col and int(r['Length'])>0,'Duplicate or invalid feature')
            vals=(float(r['NumReads']),float(r['EffectiveLength']))
            require(all(math.isfinite(x) for x in vals) and vals[0]>=0 and vals[1]>0,'Invalid estimate')
            col[k]=(int(r['Length']),r['NumReads'],r['EffectiveLength'])
        if not columns:ref={k:v[0] for k,v in col.items()}
        require(ref and {k:v[0] for k,v in col.items()}==ref,f'Quantification sets differ at sample {name}')
        columns.append(col)
    with staging(out) as tmp:
        for i,field in enumerate(['NumReads','EffectiveLength'],1):
            write_tsv(tmp/(field+'.tsv'),['id']+names,([k]+[c[k][i] for c in columns] for k in ref))
        validate_matrices(names,ref,tmp/'NumReads.tsv',tmp/'EffectiveLength.tsv')
        require(sheet_hash==digest(samples) and all(files[n]==digest(p) for n,p in paths.items()),'Quantification input changed')
        save(tmp/'run.json',dict(version=VERSION,samples=sheet_hash,quant=files,sample_design=digest(sample_design.SOURCE),
              outputs={p.name:digest(p) for p in tmp.iterdir()}))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version',action='version',version=VERSION)
    sub=parser.add_subparsers(required=True)
    for fn,fields in [(assign,'classification taxonomy out'),(matrices,'samples quant out'),(fit,'assignments samples counts lengths out')]:
        p=sub.add_parser(fn.__name__,description=fn.__doc__)
        for k in fields.split():p.add_argument('--'+k,type=Path,required=True)
        p.set_defaults(func=fn)
        if fn==assign:p.add_argument('--groups',type=Path,default=DEFAULT_GROUPS)
        if fn==fit:
            p.add_argument('--rank',choices=RANKS,required=True)
            p.add_argument('--mode',choices=['focal','exploratory'],required=True)
            p.add_argument('--taxid',type=int)
            p.add_argument('--workers',type=int,default=1)
    opts=vars(parser.parse_args())
    opts.pop('func')(**opts)
