"""Cross-check two strain panels with nucleotide and translated sequence markers."""
import argparse
import csv
from pathlib import Path
import hashlib
import itertools
import json
from collections import defaultdict,Counter
from itertools import zip_longest
from envrna import sequences,write_tsv
from search import require,digest,staging
from specificity import tiles,reverse,assess,screen
import origin,nucleotide

VERSION='0.8.0-dev'
CODE=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),
              'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def translate(s):
    return ''.join(CODE.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))

def peptides(s):
    out=[]
    for strand,nt in enumerate([s,reverse(s)]):
        for f in range(3):
            aa=translate(nt[f:])
            for j in range(8):
                i=(2*j+1)*len(aa)//16-5
                w=aa[i:i+11]
                if len(w)==11 and '*' not in w and 'X' not in w and len(set(w))>=5 and aa.find(w)==aa.rfind(w):
                    out.append((strand*3+f,j,w))
    return out

def match_words(index,sequence,width,tax):
    for i in range(len(sequence)-width+1):
        item=index.get(sequence[i:i+width])
        if item is not None:item.add(tax)

def decode_marker(s):
    return set(map(int,s.split(','))) if s else set()

def encode_marker(vals):
    return ','.join(map(str,sorted(vals)))

def manifest(fasta,panel):
    return {k:digest(v) for k,v in [('query',fasta),('reference',panel/'reference.fa'),
                 ('metadata',panel/'species.tsv'),('alignments',panel/'map/receipt.json')]}

def collect(fasta,panel,out):
    """Build evidence before supplying any targets, lineage calls, abundance or truth."""
    lookup,refs=origin.species_panel(panel/'map',fasta,panel/'reference.fa',panel/'species.tsv')
    pending={}
    nt,aa={},{}
    rows=[]
    for seq,hits in zip_longest(sequences(fasta),nucleotide.records(panel/'map')):
        require(seq and hits and seq[0]==hits[0] and len(seq[1])==hits[1],'Panel/query mismatch')
        k,s=seq
        # Use the old alignment checks here. Test lineage independently at the final join.
        raw=origin.species_decision(hits[2],refs,lookup,None)
        _,reason,best,identity,coverage,mq,rival=raw
        tax=str(best) if reason=='no_lineage_agreement' else ''
        rows.append([k,len(s),tax,'candidate' if tax else reason,best,identity,coverage,mq,rival])
        if not tax or len(s)<300 or min(float(coverage),float(identity))<.90:continue
        dna=tiles(s)
        protein=peptides(s) if dna else []
        pending[k]=dna,protein
        for _,w in dna:nt[reverse(w)]=nt.setdefault(w,set())
        for _,_,w in protein:aa.setdefault(w,set())
    hashes=defaultdict(list)
    for i,(name,s) in enumerate(sequences(panel/'reference.fa'),1):
        ref,tax,length=refs['N'+str(i)]
        require(name==ref and length==len(s),'Reference mismatch')
        require(len(s)%3==0 and s.startswith('ATG') and s[-3:] in ('TAG','TGA','TAA'),'Expected complete coding reference')
        pep=translate(s[:-3])
        require('*' not in pep and 'X' not in pep,'Internal stop or ambiguous CDS')
        hashes[tax].append(hashlib.sha256(s.encode()).digest())
        match_words(nt,s,31,tax)
        match_words(aa,pep,11,tax)
    checks={str(t):hashlib.sha256(b''.join(sorted(set(v)))).hexdigest() for t,v in hashes.items()}
    def pack():
        for row in rows:
            k=row[0]
            tax=int(row[2] or 0)
            a,b=pending.get(k,([],[]))
            good=set()
            opposing=0
            for j,(_,w) in enumerate(a):
                if nt[w]=={tax}:good.add(j)
                elif len(nt[w])==1:opposing+=1
            aa_sites={8*f+j for f,j,w in b if aa[w]=={tax}}
            yield row+[encode_marker(good),''.join(str(v) for v,w in a),opposing,encode_marker(aa_sites)]
    with staging(out) as d:
        write_tsv(d/'markers.tsv','id length taxid status best identity coverage mapq rival dna_sites thirds opposing aa_sites'.split(),pack())
        info=dict(version=VERSION,inputs=manifest(fasta,panel),species=lookup,sequences=checks,table=digest(d/'markers.tsv'),queries=len(rows))
        (d/'evidence.json').write_text(json.dumps(info,indent=2,sort_keys=True)+'\n')

def compatible(left,right):
    """Independent source samples, with unchanged single-strain species allowed."""
    a,b=left['species'],right['species']
    require(set(a)==set(b) and len(a)>1,'Species lists differ')
    dual=set()
    for t in a:
        require(all(a[t][key]==b[t][key] for key in ('genus','lineage','taxid')),'Taxonomy conflict')
        if a[t]==b[t]:
            require(left['sequences'][t]==right['sequences'][t],'Unexplained sequence change')
            continue
        for key in ['strain','biosample','assembly']:
            x,y=a[t].get(key,''),b[t].get(key,'')
            require(x.strip().lower() not in ('','na','unknown') and y.strip().lower() not in ('','na','unknown')
                and x.strip().lower()!=y.strip().lower(), 'Repeated or missing '+key)
        require(left['sequences'][t]!=right['sequences'][t],'Identical reference sets')
        dual.add(t)
    for key in ['biosample','assembly']:
        require(len({e[key] for e in list(a.values())+[b[t] for t in dual]})==len(a)+len(dual),'Reused '+key)
    require(dual,'No independent strains')
    return dual

def initial(row,species,lineage):
    tax=row['taxid']
    if not tax or lineage!=species[tax]['lineage']:return ''
    sites=decode_marker(row['dna_sites'])
    if (int(row['length'])>=300 and float(row['identity'])>=.998 and float(row['coverage'])>=.95 and
        not int(row['opposing']) and len(sites)>=4 and {row['thirds'][i] for i in sites}==set('012')):
        return tax
    return ''

def joint(a,b,primary,dual,meta):
    """Compare the original screen, its two-panel union and a concordance rule."""
    if not primary:return ('','','','','outside_primary',0,0)
    t,u=a['taxid'],b['taxid']
    first,second=[initial(row,meta,primary) for row in (a,b)]
    union='' if first and second and first!=second else first or second
    def result(call,reason,n=0,p=0):return first,second,union,call,reason,n,p
    if t and u and t!=u:return result('','opposing_species')
    if union and union not in dual:
        return result(first if first==second else '','single_strain' if first==second else 'unstable_single')
    if any(r['status'] in ('close_competitor','reporting_limit') for r in [a,b]):
        return result('','close_or_saturated')
    if any(int(r['opposing']) for r in [a,b]):return result('','opposing_marker')
    if union:return result(union,'stringent_match')
    if not t or t!=u or t not in dual:return result('','no_dual_match')
    if primary!=meta[t]['lineage']:return result('','lineage_conflict')
    if int(a['length'])<300 or max(float(r['identity']) for r in (a,b))<.99 or any(
            float(r['identity'])<.97 or float(r['coverage'])<.9 for r in (a,b)):
        return result('','limited_alignment')
    require(a['thirds']==b['thirds'],'Different query windows')
    d,e=[decode_marker(r['dna_sites']) for r in (a,b)]
    shared=len(d&e)
    translated=decode_marker(a['aa_sites']) & decode_marker(b['aa_sites'])
    frames=defaultdict(set)
    for site in translated:frames[site//8].add(site%8)
    count=max([len(index) for index in frames.values() if min(index)<4<=max(index)]+[0])
    if min(len(d),len(e))<4 or shared<2 or {a['thirds'][i] for i in d|e}!=set('012'):
        return result('','weak_dna',shared,count)
    if count<3:return result('','weak_peptide',shared,count)
    return result(t,'cross_strain',shared,count)

def read_table(p):
    with p.open() as f:yield from csv.DictReader(f,delimiter='\t')

def merge(fasta,profile,first,second,out):
    q=digest(fasta)
    meta=json.loads((profile/'origin.json').read_text())
    require(meta['inputs']['fasta']==q and meta['outputs']['catalog.tsv']==digest(profile/'catalog.tsv'),'Profile mismatch')
    info=[]
    for panel in [first,second]:
        doc=json.loads((panel/'evidence.json').read_text())
        require(doc['version']==VERSION and doc['inputs']['query']==q and doc['queries']==meta['queries']
            and doc['table']==digest(panel/'markers.tsv'),'Wrong marker evidence')
        info.append(doc)
    dual=compatible(*info)
    counts=Counter()
    def rows():
        stream=zip_longest(sequences(fasta),read_table(profile/'catalog.tsv'),read_table(first/'markers.tsv'),read_table(second/'markers.tsv'))
        for seq,r,a,b in stream:
            require(seq and r and a and b and seq[0]==a['id']==b['id']==r['transcript_id'] and
                len(seq[1])==int(a['length'])==int(b['length'])==int(r['length_nt']),'Unpaired record')
            eligible=r['channel']=='primary' and r['expanded']!=origin.UNKNOWN
            require((r['expanded']!=origin.UNKNOWN)==eligible and not(eligible and r['recovery_only']),'Ineligible lineage')
            outcome=joint(a,b,r['expanded'] if eligible else '',dual,info[0]['species'])
            require(eligible or not any(outcome[:4]),'Review candidate promoted')
            counts[outcome[4]]+=1
            yield [a['id'],r['expanded'],r['channel'],r['recovery_only'],*outcome]
    with staging(out) as d:
        name='strain_candidates.tsv'
        write_tsv(d/name,'id expanded channel recovery_only first second union screened status shared_dna shared_peptide'.split(),rows())
        require(sum(counts.values())==meta['queries'],'Partial output')
        result=dict(version=VERSION,profile=digest(profile/'origin.json'),first=digest(first/'evidence.json'),
                second=digest(second/'evidence.json'),dual=sorted(dual),automatic_species_de=False,counts=dict(counts),
                output=digest(d/name),code=digest(Path(__file__)))
        (d/'comparison.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')

def run(fasta,profile,panels,out,threads):
    with staging(out) as d:
        for side in ('first','second'):
            source=panels/side
            work=d/(side+'_input')
            work.mkdir()
            for name in ['reference.fa','species.tsv']:(work/name).symlink_to((source/name).resolve(strict=True))
            nucleotide.search(fasta,work/'reference.fa',work/'map',threads=threads)
            collect(fasta,work,d/side)
        merge(fasta,profile,d/'first',d/'second',d/'result')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='action',required=True)
    for fn,fields in [(collect,'fasta panel out'),(merge,'fasta profile first second out'),(run,'fasta profile panels out')]:
        cmd=sub.add_parser(fn.__name__)
        for flag in fields.split():cmd.add_argument(flag,type=Path)
        if fn==run:cmd.add_argument('--threads',type=int,default=4)
        cmd.set_defaults(func=fn)
    opts=vars(p.parse_args())
    opts.pop('action')
    opts.pop('func')(**opts)
