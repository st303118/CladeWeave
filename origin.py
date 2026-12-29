"""Classify using coding coverage and optional independent species evidence."""
import argparse
import csv
import gzip
from collections import Counter, defaultdict
from itertools import groupby,zip_longest,repeat
import json
from pathlib import Path
import re
from envrna import sequences,role,RESERVED,write_tsv
from search import digest,require,staging
import transfer,review_channels,nucleotide,confidence

VERSION='0.6.0-dev'
UNKNOWN='unresolved'

def best_orf(seq):
    """Return the dominant complete standard-code ORF, in strand coordinates, stop excluded."""
    seq=seq.upper().replace('U','T')
    if re.search('[^ACGT]',seq):return None
    options=[]
    for strand,s in ((1,seq),(-1,seq.translate(str.maketrans('ACGT','TGCA'))[::-1])):
        for f in range(3):
            start=None
            for i in range(f,len(s)-2,3):
                codon=s[i:i+3]
                if codon=='ATG' and start is None:start=i
                elif codon in ('TAA','TAG','TGA') and start is not None:
                    options.append((i-start,strand*(f+1),start,i))
                    start=None
    options.sort(reverse=True)
    if not options or options[0][0]<225 or (len(options)>1 and 5*options[0][0]<6*options[1][0]):
        return None
    return options[0][1:]

def coding_pass(seq,b,hits):
    """Use the entire translated hit window. Never override competitors or salvage partial ORFs."""
    if not hits or b['call:combined']!=UNKNOWN or b['info:compartment_keyword']!='0':return None
    if b['info:reason'] not in ('short_or_low_coverage','consistent_group') or b['info:decision'] not in (
        'limited_single_source','insufficient_evidence'):return None
    g=hits[0]['lineage']
    if not g or g in RESERVED or any(h['lineage']!=g for h in hits):return None
    if b['info:near_groups']!=g or b['info:nt_state'] not in ('no_alignment','limited_alignment'):return None
    if b['info:nt_state']=='limited_alignment' and b['info:nt_group_window']!=g:return None
    if b['info:candidate'] not in ('',g):return None
    called=best_orf(seq)
    if not called:return None
    frame,x,y=called
    coverage=[]
    top=max(float(h['bitscore']) for h in hits)
    for h in hits:
        i,j=sorted((int(h['qstart'])-1,int(h['qend'])-1))
        j+=1
        if frame<0:i,j=len(seq)-j,len(seq)-i
        if int(h['qframe'])!=frame or not x<=i<j<=y or (i-x)%3 or (j-i)%3:return None
        if float(h['bitscore'])==top:
            cov=(j-i)/(y-x)
            if (cov<.60 or int(h['length'])<60 or float(h['pident'])<50 or
                float(h['evalue'])>1e-12 or (int(h['send'])-int(h['sstart'])+1)/int(h['slen'])<.35):return None
            coverage.append(cov)
    return g,frame,x,y,min(coverage)

def species_panel(path,fasta,reference,species):
    meta=nucleotide.verified(path,digest(fasta),digest(reference))
    with species.open() as f:
        data=list(csv.DictReader(f,delimiter='\t'))
    lookup={int(s['taxid']):s for s in data}
    require(len(data)==len(lookup)>1 and len({s['biosample'] for s in data})==len(data)
            and len({s['assembly'] for s in data})==len(data),'Duplicate or missing species and independent sources')
    groups=defaultdict(set)
    for r in data:
        require(all(r.get(k) for k in ('genus','assembly','biosample','lineage')) and r['lineage'] not in RESERVED,
                'Incomplete species metadata')
        groups[r['genus'],r['lineage']].add(int(r['taxid']))
    require(all(len(v)>=2 for v in groups.values()),'Provide an independent same-genus competitor')
    refs={}
    with gzip.open(path/'reference.tsv.gz','rt') as f:
        for i,line in enumerate(f,1):
            uid,name,t,n=line.strip().split('\t')
            require(uid=='N'+str(i) and int(t) in lookup and int(n)>0,'Species map')
            refs[uid]=(name,int(t),int(n))
    require(set(t for _,t,n in refs.values())==set(lookup) and len(refs)==meta['sequences'],'Incomplete species index')
    return lookup,refs

def species_decision(hits,refs,lookup,primary):
    if not hits:return ('','no_anchor_hit','','','','','')
    aln=[(confidence.alignment(h,refs),int(h[11])) for h in hits]
    aln.sort(key=lambda h:(-h[0].score,-h[0].coverage,-h[0].identity,h[0].accession))
    a,mq=aln[0]
    rival=max((q.score for q,_ in aln if q.taxid!=a.taxid),default=0)
    if len(hits)>=101:state='reporting_limit'
    elif rival*10>=9*a.score:state='close_competitor'
    elif mq<30 or mq==255 or a.hi-a.lo<200 or a.coverage<.8 or a.identity<.97:state='limited_anchor'
    elif primary!=lookup[a.taxid]['lineage']:state='no_lineage_agreement'
    else:state='species_candidate'
    return (str(a.taxid) if state=='species_candidate' else '',state,a.taxid,
            f'{a.identity:.8f}',f'{a.coverage:.8f}',mq,rival)

def classify(fasta,base,broad,out,anchors=None,reference=None,species=None):
    hx,x=transfer.verified(base)
    hy,y=transfer.verified(broad)
    transfer.check_pair(x,y)
    require(digest(fasta)==y['input_sha256']['fasta'] and 'subjects.tsv.gz' in y['outputs'],'Query or subject table changed')
    args=(anchors,reference,species)
    require(all(args) or not any(args),'Species evidence needs alignments, reference and taxonomy table')
    provenance=dict(fasta=digest(fasta),base=hx,broad=hy)
    if anchors:
        lookup,refs=species_panel(anchors,fasta,reference,species)
        provenance.update(anchors=digest(anchors/'receipt.json'),reference=digest(reference),species=digest(species))
        species_rows=nucleotide.records(anchors)
    counts=Counter()
    cols=('transcript_id length_nt original expanded primary channel recovery_only orf_frame orf_start0 '
          'orf_end0 orf_coverage species_taxid species_reason best_taxid identity coverage mapq rival_score').split()
    with staging(out) as tmp,gzip.open(broad/'subjects.tsv.gz','rt') as handle:
        groups=groupby(csv.DictReader(handle,delimiter='\t'),lambda r:r['transcript_id'])
        cur,block=next(groups,(None,None))
        with (tmp/'catalog.tsv').open('w') as allf,(tmp/'recovery_only.tsv').open('w') as other:
            w,rev=[csv.writer(f,delimiter='\t',lineterminator='\n') for f in (allf,other)]
            w.writerow(cols)
            rev.writerow(cols)
            for pair,record in zip_longest(transfer.paired(base,broad),sequences(fasta)):
                require(pair and record,'Incomplete sequence set')
                a,b=pair
                k,s=record
                require(b['transcript_id']==k and len(s)==int(b['length_nt']),'Sequence identity or length')
                hits=[]
                if cur==k:
                    hits=list(block)
                    cur,block=next(groups,(None,None))
                require(len(hits)==int(b['info:near_subjects'] or 0) and all(int(h['qlen'])==len(s) for h in hits),'Protein evidence mismatch')
                paired,src,_=transfer.decide(a,b)
                primary=b['call:combined']
                channel,g=review_channels.channel(primary,paired,src)
                recovery=g if channel=='recovery_only' else ''
                details=('','','','')
                if channel=='unresolved':
                    call=coding_pass(s,b,hits)
                    if call and not transfer.conflict(a,call[0]):
                        primary,f,i,j,v=call
                        details=(f,i,j,f'{v:.6f}')
                        channel='coding'
                species_call=('','no_species_panel','','','','','')
                if anchors:
                    uid,n,rows=next(species_rows,(None,None,None))
                    require(k==uid and n==len(s),'Species alignment order')
                    species_call=species_decision(rows,refs,lookup,primary)
                require(not recovery or (primary==UNKNOWN and not species_call[0]),'Recovery overlap')
                row=(k,len(s),a['call:combined'],b['call:combined'],primary,channel,recovery,*details,*species_call)
                w.writerow(row)
                if recovery:rev.writerow(row)
                counts[channel,primary]+=1
        require(cur is None and (not anchors or next(species_rows,None) is None),'Extra evidence')
        require(sum(counts.values())==y['search']['transcripts'],'Profile size')
        for mode in y['manifests']:
            target=y['target'] if mode=='focal' else None
            write_tsv(tmp/(mode+'.tsv'),'channel lineage role transcripts'.split(),
                      ((ch,g,role(g,target),n) for (ch,g),n in sorted(counts.items())))
        (tmp/'origin.json').write_text(json.dumps(dict(version=VERSION,inputs=provenance,code=digest(Path(__file__)),
            mode=y['mode'],target=y['target'],queries=sum(counts.values()),outputs={f.name:digest(f) for f in tmp.iterdir()}),indent=2)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for flag in ('base','broad','fasta','out','anchors','reference','species'):
        parser.add_argument('--'+flag,required=flag in ('base','broad','fasta','out'),type=Path)
    classify(**vars(parser.parse_args()))
