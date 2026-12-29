"""Run focal and exploratory profiles from a preassembled FASTA and two reference panels."""
import argparse
import csv
import json
import os
from collections import Counter
from pathlib import Path
import subprocess
import sys
import origin
import specificity
import strain_support
from envrna import write_tsv,role
from search import require,staging,digest

ROOT=Path(__file__).resolve().parent

def report(profile,out,inputs=None):
    """Keep lower-precision additions out of the default lineage counts."""
    meta=json.loads((profile/'origin.json').read_text())
    require(meta['outputs']['catalog.tsv']==digest(profile/'catalog.tsv'),'Damaged catalog')
    audit=specificity.validate(profile,meta,*inputs) if inputs else {}
    count=Counter()
    channels=Counter()
    with staging(out) as tmp:
        with (profile/'catalog.tsv').open() as f,(tmp/'transcripts.tsv').open('w') as dest:
            w=csv.writer(dest,delimiter='\t',lineterminator='\n')
            w.writerow('transcript_id length_nt lineage coding_candidate recovery_candidate species_candidate_taxid species_status candidate_genus exclusive_markers covered_thirds rival_markers'.split())
            for r in csv.DictReader(f,delimiter='\t'):
                g=r['expanded']
                coding=r['primary'] if r['channel']=='coding' else ''
                review=r['recovery_only']
                require(sum([g!=origin.UNKNOWN,bool(coding),bool(review)])<=1,'Overlapping profiles')
                state=specificity.screen(r) if inputs else ('markers_unchecked' if r['species_taxid'] else r['species_reason'])
                genus,state,n,z,v=audit.get(r['transcript_id'],('',state,0,0,0))
                tid=r['species_taxid'] if state=='panel_supported' and genus and r['channel']=='primary' else ''
                require(not tid or (n>=4 and z==3 and not v and g!=origin.UNKNOWN),'Bad species evidence')
                count[g]+=1
                channels[r['channel']]+=1
                w.writerow([r['transcript_id'],r['length_nt'],g,coding,review,tid,state,genus,n,z,v])
        require(sum(count.values())==meta['queries'],'Missing transcripts')
        modes=['focal','exploratory'] if meta['mode']=='both' else [meta['mode']]
        for mode in modes:
            target=meta['target'] if mode=='focal' else None
            write_tsv(tmp/(mode+'.tsv'),['lineage','role','transcripts'],
                      ((g,role(g,target),n) for g,n in sorted(count.items())))
        record=dict(version=strain_support.VERSION,marker_screen=bool(inputs),screen_sha256=digest(Path(specificity.__file__)),mode=meta['mode'],target=meta['target'],queries=meta['queries'],
                    primary=dict(count),channels=dict(channels),automatic_species_de=False,
                    origin=digest(profile/'origin.json'),outputs={p.name:digest(p) for p in tmp.iterdir()})
        (tmp/'summary.json').write_text(json.dumps(record,indent=2)+'\n')
        return record

def pipeline(a):
    def run(name,*args):
        subprocess.run([sys.executable,'-B',str(ROOT/name),*map(str,args)],check=True)
    require(not a.strain_policy or a.strain_panels,'--strain-policy needs --strain-panels')
    def strains(d,profile,result):
        work=d/'strains'
        strain_support.run(a.fasta,profile,a.strain_panels,work,a.threads)
        result=dict(result,diagnostic_strains='strains/result/strain_candidates.tsv')
        if a.strain_policy:
            import calibrate_strains
            calibrate_strains.apply(work/'first',work/'second',work/'result',a.strain_policy,work/'calibrated')
            result['calibrated_strains']='strains/calibrated/assignments.tsv'
        return result
    if a.strain_panels:
        require(a.fasta and not any([a.species,a.anchor_reference,a.saved_anchors]) and a.threads>=1,
                'Use --strain-panels with --fasta and no single-panel inputs')
    if a.profile:
        require(not any([a.panels,a.taxonomy,a.mode,a.target]),'Do not mix saved profiles and new searches')
        if a.strain_panels:
            with staging(a.out) as d:
                result=report(a.profile,d/'summary')
                return strains(d,a.profile,result)
        saved=(a.fasta,a.saved_anchors,a.anchor_reference,a.species)
        require(all(saved) or not any(saved),'To recheck species supply --fasta, --saved-anchors, --anchor-reference and --species together')
        return report(a.profile,a.out,saved if all(saved) else None)
    require(not a.saved_anchors,'Use --saved-anchors with --profile only')
    require(all([a.fasta,a.panels,a.taxonomy,a.mode]) and a.threads>=1,'Specify FASTA, panels, taxonomy and mode')
    require(bool(a.target)==(a.mode!='exploratory'),'Specify a target for focal or both modes only')
    require(bool(a.species)==bool(a.anchor_reference),'Supply both the species manifest and the reference')
    with staging(a.out) as d:
        for arm in ('base','broad'):
            db=d/(arm+'_index')
            run('search.py','index','--proteins',a.panels/(arm+'.faa'),'--out',db,'--threads',a.threads)
            run('annotate.py','--mode',a.mode,'--fasta',a.fasta,'--db',db,
                '--nucleotide',a.panels/(arm+'.fna'),'--nodes',a.taxonomy/'nodes.dmp',
                '--merged',a.taxonomy/'merged.dmp','--threads',a.threads,'--out',d/arm,
                *(['--target',a.target] if a.target else []))
        opts=['--base',d/'base','--broad',d/'broad']
        run('transfer.py',*opts,'--out',d/'pair')
        run('review_channels.py',*opts,'--comparison',d/'pair','--out',d/'review')
        if a.species:
            run('nucleotide.py','--fasta',a.fasta,'--reference',a.anchor_reference,'--out',d/'anchors','--threads',a.threads)
        origin.classify(a.fasta,d/'base',d/'broad',d/'profile',d/'anchors' if a.species else None,a.anchor_reference,a.species)
        inputs=(a.fasta,d/'anchors',a.anchor_reference,a.species) if a.species else None
        result=report(d/'profile',d/'summary',inputs)
        if a.strain_panels:
            return strains(d,d/'profile',result)
        return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('fasta','panels','taxonomy','anchor-reference','species','profile','out'):
        p.add_argument('--'+key,type=Path,required=key=='out')
    p.add_argument('--mode',choices=['focal','exploratory','both'])
    p.add_argument('--target')
    p.add_argument('--strain-policy',type=Path,help='Eligibility file fitted to independent labeled queries with the same panels')
    p.add_argument('--strain-panels',type=Path,help='Two strain CDS panels in first/ and second/')
    p.add_argument('--saved-anchors',type=Path)
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--version',action='version',version=strain_support.VERSION)
    print(json.dumps(pipeline(p.parse_args()),indent=2))
