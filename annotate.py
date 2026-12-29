#!/usr/bin/env python3
"""Search a nucleotide FASTA locally and report lineage and protein evidence."""
import argparse
from collections import Counter
import csv
from dataclasses import dataclass
import gzip
import html
from itertools import groupby
import json
import math
from pathlib import Path
import re

import envrna
from envrna import digest, read_text, write_tsv
from search import (check, require, search, staging, FIELDS, SETTINGS,
                    INDEX_OUTPUTS, SEARCH_OUTPUTS)
from taxonomy import Taxonomy, DEFAULT_GROUPS

VERSION = "0.3.0-dev"
MIN_AA = 30
MIN_COVERAGE = 0.50
XREF = ["Gene Ontology IDs","EC number","InterPro","Pfam","KEGG"]
INFO = ("reason support lca_taxid near_groups near_subjects taxids best_accession "
        "best_taxid organism protein gene record_type bitscore evalue pident aligned_aa "
        "query_coverage query_start query_end frame protein_coverage matching_top_scores "
        "compartment_keyword annotation_state ref_GO ref_EC ref_InterPro ref_Pfam ref_KEGG").split()


@dataclass(frozen=True)
class Ref:
    accession: str
    taxid: int
    name: str
    species: str
    gene: str
    kind: str


@dataclass
class Hit:
    ref: Ref
    bits: float
    evalue: float
    identity: float
    aa: int
    start: int
    end: int
    length: int
    frame: int
    scov: float

    @property
    def coverage(self):
        return (abs(self.end-self.start)+1)/self.length


def read_references(db, expected):
    refs = [None]
    with read_text(db/'reference.tsv.gz') as f:
        for i,line in enumerate(f,1):
            pid,acc,tax,name,org,gene,kind = line.rstrip('\r\n').split('\t')
            require(pid==f'P{i}' and int(tax)>0,'Bad subject mapping')
            refs.append(Ref(acc,int(tax),name,org,gene,kind))
    require(len(refs)==expected+1,'Reference count differs')
    return refs


def read_xrefs(path):
    refs={}
    if path:
        with read_text(path) as f:
            rows=csv.reader(f,delimiter='\t',strict=True)
            cols=next(rows,[])
            require(cols==['Entry']+XREF,'Use the documented UniProt fields in order')
            for row in rows:
                require(len(row)==len(cols) and row[0] and row[0] not in refs,
                        'Incomplete or duplicate UniProt identifier')
                refs[row[0]]=row[1:]
        require(refs,'Empty cross-reference table')
    return refs


def parse(row, refs, length):
    _,pid,bs,ev,ident,n,x,y,ql,u,v,sl,fr = row
    i=int(pid[1:])
    require(0<i<len(refs) and pid==f'P{i}', 'Unknown subject')
    x,y,ql,u,v,sl,fr=map(int,[x,y,ql,u,v,sl,fr])
    require(ql==length and 1<=x<=ql and 1<=y<=ql and 1<=u<=v<=sl and
            fr in (-3,-2,-1,1,2,3) and (y-x)*fr>0,'Invalid alignment coordinates')
    hit=Hit(refs[i],float(bs),float(ev),float(ident),int(n),x,y,ql,fr,(v-u+1)/sl)
    require(math.isfinite(hit.bits) and hit.bits>0 and 0<=hit.evalue<=1e-5 and
            0<=hit.identity<=100 and hit.aa>0, 'Invalid alignment statistics')
    return hit


def classify(hits, tree, xrefs):
    """All returned near-best competitors can veto the leading assignment."""
    if not hits:
        return 'no_hit',dict(reason='no_match',support='none',annotation_state='no_match'),set()
    hits=sorted(hits,key=lambda h:(-h.bits,h.evalue,-h.coverage,h.ref.accession))
    best=hits[0]
    taxids={h.ref.taxid for h in hits}
    labels={tree.label(t) for t in taxids}
    named=labels-{None}
    lca=tree.lca(taxids)
    ref=best.ref
    ties=[h for h in hits if h.bits==best.bits]
    enough=best.aa>=MIN_AA and best.coverage>=MIN_COVERAGE
    if not enough:
        call,reason='unresolved','short_or_low_coverage'
    elif len(named)>1:
        call,reason='mixed','competing_groups'
    elif not lca:
        call,reason='unresolved','taxid_not_in_tree'
    elif None in labels:
        call,reason='unresolved','outside_group_map'
    elif any(h.aa<MIN_AA or h.coverage<MIN_COVERAGE for h in ties):
        call,reason='unresolved','short_tied_hit'
    else:
        call,reason=next(iter(named)),'consistent_group'
        require(tree.label(lca)==call,'Group does not contain LCA')
    comp=any(re.search(r'plastid|chloroplast|mitochondri|apicoplast|cyanelle',
                       h.ref.name,re.I) for h in hits)
    ambiguous_function=len({h.ref.name for h in ties})>1
    state=('short_match' if best.aa<MIN_AA else
           'competing_titles' if ambiguous_function else
           'uncharacterized' if re.search('uncharacterized|hypothetical protein',ref.name,re.I)
           else 'protein_similarity')
    fields=dict(reason=reason,support=('none' if reason!='consistent_group' else
                 'multiple_taxids' if len(taxids)>1 else 'single_taxid'),
                lca_taxid=lca or '',near_groups=';'.join(sorted(named)),near_subjects=len(hits),
                taxids=';'.join(map(str,sorted(taxids))),best_accession=ref.accession,
                best_taxid=ref.taxid,organism=ref.species,protein=ref.name,gene=ref.gene,
                record_type=ref.kind,bitscore=best.bits,evalue=best.evalue,pident=best.identity,
                aligned_aa=best.aa,query_coverage=f'{best.coverage:.6f}',query_start=best.start,
                query_end=best.end,frame=best.frame,protein_coverage=f'{best.scov:.6f}',
                matching_top_scores=len(ties),compartment_keyword=int(comp),annotation_state=state)
    if ref.accession in xrefs:
        fields.update(zip(INFO[-5:],xrefs[ref.accession]))
    return call,fields,named


def abundance(path):
    """Key by ID. Ignore all prior classifications, annotations and TPM fields."""
    amounts={}
    samples=[]
    if path:
        with read_text(path) as f:
            rows=csv.reader(f,delimiter='\t',strict=True)
            cols=next(rows,[])
            require(cols[:2]==['transcript_id','length_nt'] and len(cols)==len(set(cols)),
                    'Invalid abundance header')
            idx=[i for i,c in enumerate(cols) if c.startswith('fragments:')]
            samples=[cols[i] for i in idx]
            require(samples,'Missing fragments:SAMPLE fields')
            for row in rows:
                require(len(row)==len(cols) and row[0] not in amounts,'Invalid or repeated abundance row')
                amounts[row[0]]=(int(row[1]),[row[i] for i in idx])
    return samples,amounts


def annotate(stage, db, matches, tree, refs, xrefs, sample_file, target):
    counts={k:Counter() for k in ['reason','lineage','annotation_state','support','xref']}
    samples,amounts=abundance(sample_file)
    headers=['transcript_id','length_nt','call:protein_search']+['info:'+x for x in INFO]+samples
    with read_text(matches/'unmatched.txt.gz') as src:
        missed={s.strip() for s in src}
    nmiss=len(missed)
    n=0
    with read_text(matches/'queries.tsv.gz') as qf,read_text(matches/'matches.tsv.gz') as mf, \
            gzip.open(stage/'evidence.tsv.gz','wt',newline='',compresslevel=3) as ev, \
            gzip.open(stage/'subjects.tsv.gz','wt',newline='',compresslevel=3) as raw, \
            (stage/'target_matches.tsv').open('w',newline='') as targets:
        def writer(stream, header):
            w=csv.writer(stream,delimiter='\t',lineterminator='\n')
            w.writerow(header)
            return w
        ew=writer(ev,headers)
        hw=writer(raw,['transcript_id','accession','taxid','lineage','protein']+FIELDS[2:])
        tw=writer(targets,['transcript_id','length_nt','target','sources'])
        groups=groupby(csv.reader(mf,delimiter='\t'),lambda r:r[0])
        q,rows=next(groups,(None,None))
        for n,line in enumerate(qf,1):
            uid,key,size=line.rstrip('\r\n').split('\t')
            require(uid==f'Q{n}','Invalid query order')
            length=int(size)
            hits=[]
            if q==uid:
                require(uid not in missed,'Conflicting match status')
                for row in rows:
                    hit=parse(row,refs,length)
                    hits.append(hit)
                    hw.writerow([key,hit.ref.accession,hit.ref.taxid,
                                 tree.label(hit.ref.taxid) or '',hit.ref.name]+row[2:])
                q,rows=next(groups,(None,None))
            else:
                require(uid in missed,'Incomplete query accounting: '+key)
                missed.remove(uid)
            call,fields,named=classify(hits,tree,xrefs)
            samples_for_id=[]
            if samples:
                require(key in amounts,'Missing fragment estimates for '+key)
                m,samples_for_id=amounts.pop(key)
                require(length==m,'Abundance reference length differs')
            ew.writerow([key,length,call]+[fields.get(k,'') for k in INFO]+samples_for_id)
            if target in named:
                tw.writerow([key,length,target,'protein_search_near_best'])
            counts['lineage'][call if call not in envrna.RESERVED else 'unresolved']+=1
            for k in ('reason','annotation_state','support'):
                counts[k][fields[k]]+=1
            for k in INFO[-5:]:
                if fields.get(k):
                    counts['xref'][k]+=1
    if not target:
        (stage/'target_matches.tsv').unlink()
    require(q is None and not amounts and not missed and nmiss==counts['reason']['no_match'],
            'Input and output membership mismatch')
    return counts


def overview(stage, stats, modes, reference, xref_count):
    esc=html.escape
    lines=['<!doctype html><html lang="en"><meta charset="utf-8">',
           '<meta name="viewport" content="width=device-width,initial-scale=1">',
           '<title>Transcript annotation</title><style>body{font:16px/1.55 system-ui;margin:4% auto;max-width:880px;padding:0 5%;color:#173344}h2{font-size:1.2em}small,a{color:#146354}table{border-collapse:collapse;width:100%}td,th{padding:5px;text-align:right;border-bottom:1px solid #dae7e6}td:first-child,th:first-child{text-align:left}nav{padding:1em;background:#ecf5f4}</style>',
           '<small>ENVIRONMENTAL RNA-SEQ / TRANSLATED SEARCH</small><h1>Transcript annotation</h1>']
    total=sum(stats['reason'].values())
    lines.append(f'<p>{total:,} transcripts searched against {reference:,} proteins. '
                 f'{total-stats["reason"]["no_match"]:,} matched a reference. '
                 f'{stats["reason"]["consistent_group"]:,} received a broad lineage call.</p>')
    lines.append('<nav>'+' · '.join(f'<a href="{m}/report.html">{m.capitalize()} profile</a>' for m in modes)+'</nav>')
    lines.append('<p>Lineage calls require an alignment of at least 30 amino acids covering at least half of the nucleotide query. All returned matches in the top 10% score window must fall in the same reporting group. A call is provisional. Multiple taxonomic IDs can represent strains of one species.</p>')
    for key,title in [('lineage','Lineages'),('reason','Decision for each transcript'),
                      ('annotation_state','Protein evidence'),('xref','Top reference cross-references')]:
        if key=='xref' and not xref_count:
            continue
        lines.append(f'<h2>{title}</h2><table><tr><th>Category</th><th>Transcripts</th><th>% of all</th></tr>')
        for name,count in stats[key].most_common():
            lines.append(f'<tr><td>{esc(name.replace("_"," "))}</td><td>{count:,}</td><td>{count*100/total:.2f}</td></tr>')
        lines.append('</table>')
    lines.append('<p>Protein descriptions and database identifiers describe reference matches. Tied titles and organelle keywords are flagged. Functions, cellular compartments and species identity require further evidence. Cross-reference counts can overlap.</p>')
    lines.append('<p><a href="evidence.tsv.gz">All transcripts</a> · <a href="subjects.tsv.gz">Competing hits</a> · <a href="run.json">Provenance</a></p></html>')
    (stage/'index.html').write_text('\n'.join(lines),encoding='utf-8')


def run(a):
    require((a.mode=='exploratory')==(a.target is None),'Set --target for focal or both modes only')
    inputs={k:getattr(a,k) for k in ('fasta','nodes','groups','merged','functions','abundance')
            if getattr(a,k)}
    nt=getattr(a,'nt_matches',None)
    require(not nt or getattr(a,'nucleotide',None),'--nt-matches requires --nucleotide')
    if getattr(a,'nucleotide',None):
        inputs['nucleotide']=a.nucleotide
    hashes={k:digest(v) for k,v in inputs.items()}
    if a.fasta_sha256:
        require(a.fasta_sha256==hashes['fasta'],'Input FASTA checksum mismatch')
    tree=Taxonomy(a.nodes,a.merged,a.groups)
    if a.target:
        require(a.target in tree.roots.values(),'Unknown --target in group map')
    index=check(a.db,'index-v1', INDEX_OUTPUTS)
    with staging(a.out) as stage:
        matches=a.matches
        if matches is None:
            matches=stage/'search'
            search(a.fasta,a.db,matches,a.diamond,a.threads)
        binding=check(matches,'search-v1', SEARCH_OUTPUTS)
        require(binding['fasta_sha256']==hashes['fasta'] and
                binding['db_sha256']==index['output_sha256'] and
                binding['reference_sha256']==index['source_sha256'] and
                binding['fields']==FIELDS and binding['command'][-len(FIELDS):]==FIELDS and
                binding['command'][-len(FIELDS)-2-len(SETTINGS):-len(FIELDS)-2]==SETTINGS,
                'Search uses different FASTA, database, settings or fields')
        refs=read_references(a.db,index['n_proteins'])
        xrefs=read_xrefs(a.functions)
        overlap=sum(r.accession in xrefs for r in refs[1:]) if xrefs else 0
        require(not xrefs or overlap, 'No reference IDs match the supplied functions')
        stats=annotate(stage,a.db,matches,tree,refs,xrefs,a.abundance,a.target)
        del refs,xrefs
        require(stats['reason']['no_match']==binding['unmatched'] and
                sum(stats['lineage'].values())==binding['transcripts'],'Search accounting mismatch')
        extra={}
        if 'nucleotide' in inputs:
            import nucleotide, fusion
            if nt is None:
                nt=stage/'nucleotide'
                nucleotide.search(a.fasta,a.nucleotide,nt,a.threads,a.minimap2)
            meta=nucleotide.verified(nt,hashes['fasta'],hashes['nucleotide'])
            extra=dict(protein_counts=stats,nt_search=meta)
            stats=fusion.integrate(stage,nt,meta,tree,a.target)
            require(nucleotide.verified(nt,hashes['fasta'],hashes['nucleotide'])==meta,
                    'Nucleotide search changed during annotation')
        del tree
        modes=['exploratory','focal'] if a.mode=='both' else [a.mode]
        manifests={}
        for mode in modes:
            focal=(mode=='focal')
            result=envrna.run(a.fasta,stage/mode,mode,stage/'evidence.tsv.gz',
                              a.target if focal else None,hashes['fasta'],
                              stage/'target_matches.tsv' if focal else None)
            require(result['profile']['lineages']==stats['lineage'],'Profile/annotation mismatch')
            manifests[mode]=digest(stage/mode/'manifest.json')
        require(all(digest(v)==hashes[k] for k,v in inputs.items()),'Input changed during annotation')
        if extra:
            fusion.overview(stage,stats,extra['protein_counts'],modes,a.target,index['n_proteins'],meta)
        else:
            overview(stage,stats,modes,index['n_proteins'],overlap)
        items={p.name:digest(p) for p in stage.iterdir() if p.is_file()}
        record=dict(version=VERSION,code={p.name:digest(p) for p in Path(__file__).parent.glob('*.py')},
                    input_sha256=hashes,db=index,search=binding,mode=a.mode,target=a.target,
                    group_definitions=a.groups.read_text(),min_aligned_aa=MIN_AA,min_query_coverage=MIN_COVERAGE,
                    reference_accessions_with_xref_rows=overlap,counts=stats,manifests=manifests,
                    outputs=items,**extra)
        (stage/'run.json').write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
    return stats


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('fasta','db','nodes','out'):
        p.add_argument('--'+name,required=True,type=Path)
    for name in ('matches','merged','functions','abundance','nucleotide','nt-matches'):
        p.add_argument('--'+name,type=Path)
    p.add_argument('--minimap2',default='minimap2')
    p.add_argument('--mode',required=True,choices=('exploratory','focal','both'))
    p.add_argument('--target')
    p.add_argument('--groups',type=Path,default=DEFAULT_GROUPS)
    p.add_argument('--fasta-sha256')
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--diamond',default='diamond')
    try:
        print(json.dumps(run(p.parse_args()),indent=2))
    except (OSError,ValueError,RuntimeError,csv.Error) as e:
        p.error(str(e))
