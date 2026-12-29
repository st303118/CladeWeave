"""Prepare a new-species test, masking identical sequences and source taxa from both arms."""
import argparse
import csv
from collections import Counter
import hashlib
import json
from pathlib import Path
import random
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent),str(HERE.parents[1])]
from challenge import tr, rc, exclude
from panels import input_file
from taxonomy import Taxonomy
from search import staging, digest, parse_header, proteins, require
from envrna import write_tsv, DNA

SEED = 1716453
SOURCES = HERE/'sources.tsv'


def sources():
    with SOURCES.open() as f:
        src=list(csv.DictReader(f,delimiter='\t'))
    require(len(src)==len({r['assembly'] for r in src})==30,'Missing or duplicate assembly')
    return src


def query_pool(path):
    for header,s in proteins(path):
        loc=re.search(r'GeneID:(\d+)',header) or re.search(r'\[locus_tag=([^\]]+)\]',header)
        acc=re.search(r'\[protein_id=([A-Z]{2,3}_?\d+\.\d+)\]',header)
        if (not loc or not acc or '<' in header or '>' in header or
                not 300<=len(s)<=6000 or len(s)%3 or not s.startswith('ATG') or
                not re.fullmatch('[ACGT]+',s)):
            continue
        yield loc[1],acc[1],s


def mixture(label):
    if label=='outside':
        return ['outside']*350
    if label=='Rhodophyta':
        return ['balanced']*350+['rare']*11
    return ['balanced']*350+['rare']*297+['absent']*100


def draw(root,src):
    rng=random.Random(SEED)
    loci=set()
    words=set()
    peptides=set()
    rows=[]
    for entry in src:
        if entry['use']!='test':continue
        group=entry['group']
        assembly=entry['assembly']
        candidates=list(query_pool(input_file(root,entry,'cds_from_genomic.fna')))
        rng.shuffle(candidates)
        todo=mixture(group)[::-1]
        for loc,acc,seq in candidates:
            if (assembly,loc) in loci:continue
            pep=tr(seq)
            if pep[-1]!='*' or '*' in pep[:-1] or pep in peptides:continue
            offset=3*rng.randrange(len(pep)-60)
            short=seq[offset:offset+180]
            part=tr(short)
            if part in words:continue
            words.add(part)
            loci.add((assembly,loc))
            peptides.add(pep)
            sample=todo.pop()
            variants=[(sample,seq,group)]
            if sample=='balanced':
                variants.extend([('short',short,group),('shuffled',''.join(rng.sample(short,180)),'control')])
            for test,s,g in variants:
                if rng.randrange(2):s=rc(s)
                key=hashlib.sha256(str(rng.getrandbits(128)).encode()).hexdigest()[:20]
                rows.append((key,test,entry['taxid'],assembly,loc,acc,g,s))
            if not todo:break
        require(not todo,'Insufficient loci in '+assembly)
    require(len(loci)==10000 and len(rows)==19800==len(set(r[0] for r in rows)),'Mixture size')
    rng.shuffle(rows)
    return rows,words


def extra(root,src,kind):
    for entry in src:
        if entry['use']!='reference':continue
        tid=int(entry['taxid'])
        category='protein.faa' if kind=='faa' else 'cds_from_genomic.fna'
        for head,s in proteins(input_file(root,entry,category)):
            if kind=='faa':
                accession,description=head.split(' ',1)
                tag='ref' if entry['assembly'].startswith('GCF_') else 'gb'
                title=description.rsplit(' [',1)[0]
                head=f"{tag}|{accession}|{tid} {title} OS={entry['organism']}"
            else:
                if len(s)<100:continue
                require(DNA.fullmatch(s),'Unexpected nucleotide')
                head=entry['assembly']+':'+head.split()[0]+' taxid='+str(tid)
            yield head,s


def blocked(src,tree):
    excluded={}
    for r in src:
        tid=int(r['taxid'])
        path=tree.path(tid)
        require(path and (tree.label(tid) or 'outside')==r['group'],'Unexpected lineage '+str(tid))
        if r['use']=='test':
            genus=set(path)&tree.genera
            if tid==483367:
                # No genus for Pavlovales sp. CCMP2436. Remove its unranked parent too.
                require(not genus and path[1]==483366,'Check the Pavlovales node')
                excluded[tid]=483366
            else:
                require(len(genus)==1,'Ambiguous genus')
                excluded[tid]=genus.pop()
    for r in src:
        if r['use']=='reference':
            require(not set(excluded.values()).intersection(tree.path(int(r['taxid']))),'Related panel includes a test genus')
    return excluded


def prepare(inputs,original,tax,out,production=False):
    src=sources()
    tree=Taxonomy(tax/'nodes.dmp',tax/'merged.dmp')
    meta=json.loads((original/'panel.json').read_text())
    require(meta['aa']==digest(original/'panel.faa') and meta['nt']==digest(original/'panel.fna'),'Reference changed')
    roots={} if production else blocked(src,tree)
    if not production:
        rows,words=draw(inputs,src)
        # A full query contains its reserved window in the source orientation.
        p_mask=exclude(words,29,9)
        dna={r[-1][:180] for r in rows}
        n_mask=exclude(dna|{rc(s) for s in dna},80,15)
    with staging(out) as stage:
        if not production:
            write_tsv(stage/'truth.tsv','id sample taxid assembly locus accession origin'.split(),
                      [r[:-1] for r in rows])
            with (stage/'queries.fa').open('w') as f:
                for r in rows:f.write('>'+r[0]+'\n'+r[-1]+'\n')
        stats=Counter()
        removed=Counter()
        for kind in ['faa','fna']:
            seen=set()
            with (stage/('broad.'+kind)).open('w') as broad, (stage/('base.'+kind)).open('w') as base:
                for name,seqs in [('base',proteins(original/('panel.'+kind))),('addition',extra(inputs,src,kind))]:
                    for head,seq in seqs:
                        acc,tid=parse_header(head)[:2] if kind=='faa' else (head.split()[0],int(head.split('taxid=')[1]))
                        path=tree.path(tid)
                        if not production:
                            if not path:
                                stats[kind+'_unknown']+=1
                                continue
                            veto=next((i for i in roots.values() if i in path),None)
                            if veto:
                                removed[kind+'_'+str(veto)]+=1
                                continue
                            if (p_mask if kind=='faa' else n_mask)(seq):
                                stats[kind+'_exact']+=1
                                continue
                        require(acc not in seen,'Duplicate identifier '+acc)
                        seen.add(acc)
                        stats[kind+'_'+name]+=1
                        line='>'+head+'\n'+seq+'\n'
                        broad.write(line)
                        if name=='base':base.write(line)
        record=dict(mode='production' if production else 'challenge',seed=SEED,
                    input_aa=meta['aa'],input_nt=meta['nt'],excluded=roots,
                    counts=stats,removed_by_node=removed,sources_sha256=digest(SOURCES),
                    inputs={str(p.relative_to(inputs)):digest(p) for r in src if not production or r['use']=='reference'
                            for p in sorted((inputs/r['assembly']).iterdir()) if p.is_file()},
                    outputs={p.name:digest(p) for p in stage.iterdir()})
        (stage/'panel.json').write_text(json.dumps(record,indent=2,sort_keys=True))
        print(dict(stats),flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ('inputs','original','tax','out'):cli.add_argument(name,type=Path)
    cli.add_argument('--production',action='store_true',help='Use unmasked references for a field sample')
    prepare(**vars(cli.parse_args()))
