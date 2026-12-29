"""Build a deterministic, blinded external challenge with genus-held-out references."""
import csv, gzip, hashlib, itertools, json, random, re, sys
from collections import Counter
from pathlib import Path
import argparse
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from taxonomy import Taxonomy
from search import proteins,parse_header,require,digest
ORIGINS={
'GCF_000091205.1_ASM9120v1':('Cyanidioschyzon','Rhodophyta',280699),
'GCF_000150955.2_ASM15095v2':('Phaeodactylum','stramenopiles',556484),
'GCF_000002945.2_ASM294v3':('Schizosaccharomyces','fungi',284812),
'GCF_000001735.4_TAIR10.1':('Arabidopsis','green_plants',3702)}
CODE=dict(zip(map(''.join,itertools.product('TCAG', repeat=3)),
              'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def translate(seq):
    return ''.join(CODE[seq[i:i+3]] for i in range(0,len(seq),3))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,required=True,help='Reference proteins, RefSeq CDS and checksum files')
    p.add_argument('--taxonomy',type=Path,required=True,help='Folder with nodes.dmp and merged.dmp')
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--previous-truth',type=Path,help='Exclude these loci and build paired follow-up panels')
    args=p.parse_args()
    I,TAX,V=args.inputs,args.taxonomy,args.out
    V.mkdir(parents=True,exist_ok=False)
    previous=set()
    if args.previous_truth:
        with args.previous_truth.open() as f:
            previous={(r['assembly'],r['locus']) for r in csv.DictReader(f,delimiter='\t')}
        require(len(previous)==2000,'Expected first-trial truth table')
    seed=461293 if previous else 854967
    reference=I/('expanded.faa.gz' if previous else 'swissprot.faa.gz')
    tree=Taxonomy(TAX/'nodes.dmp',TAX/'merged.dmp')
    samples=[]
    rng=random.Random(seed)
    original={}
    genera=set()
    peptides=set()
    fragments=set()
    for asm,(genus,group,taxid) in ORIGINS.items():
        require(tree.label(taxid)==group,'taxon definition mismatch')
        genus_ids=[i for i in tree.path(taxid) if i in tree.genera]
        require(len(genus_ids)==1,'unknown genus')
        genera.update(genus_ids)
        path=I/(asm+'.cds.gz')
        md5=hashlib.md5(path.read_bytes()).hexdigest()
        expected=[line.split()[0] for line in (I/(asm+'.md5')).read_text().splitlines()
                  if line.split() and line.split()[-1]=='./'+asm+'_cds_from_genomic.fna.gz']
        require(expected==[md5],asm)
        original[asm]=dict(taxid=taxid,group=group,md5=md5,sha256=digest(path),genus=genus)
        pool=[]
        for h,s in proteins(path):
            loc=re.search(r'\[(?:locus_tag|GeneID)=([^\]]+)',h)
            accession=re.search(r'\[protein_id=([^\]]+)',h)
            if not loc or not accession or '<' in h or '>' in h: continue
            if not (300<=len(s)<=6000 and len(s)%3==0 and re.fullmatch('[ACGT]+',s) and s.startswith('ATG')):continue
            if not re.match(r'^(?:XP|NP)_',accession[1]):continue
            aa=translate(s)
            if aa.endswith('*') and '*' not in aa[:-1]:pool.append((loc[1],accession[1],s,aa[:-1]))
        rng.shuffle(pool)
        picked=set()
        for loc,protein,s,aa in pool:
            if (asm,loc) in previous or loc in picked or aa in peptides:continue
            start=rng.randrange(len(aa)-60+1)
            frag=aa[start:start+60]
            if frag in fragments:continue
            picked.add(loc)
            peptides.add(aa)
            fragments.add(frag)
            part=s[start*3:start*3+180]
            shuffled=list(part)
            rng.shuffle(shuffled)
            for kind,seq in [('cds',s),('short',part),('shuffled',''.join(shuffled))]:
                orient=rng.choice(['+','-'])
                if orient=='-':seq=seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
                q='b'+hashlib.sha256((asm+protein+kind).encode()).hexdigest()[:16]
                samples.append((q,seq,kind,asm,loc,protein,group if kind!='shuffled' else 'negative',orient))
            if len(picked)==500:break
        require(len(picked)==500, f'Not enough complete CDS from {asm}: {len(picked)}')
    rng.shuffle(samples)
    with (V/'queries.fa').open('x') as fa,(V/'truth.tsv').open('x') as truth:
        w=csv.writer(truth,delimiter='\t',lineterminator='\n')
        w.writerow(['id','test','assembly','locus','accession','expected','strand'])
        for q,seq,*keys in samples:
            fa.write(f'>{q}\n{seq}\n')
            w.writerow([q]+keys)
    # A 60-residue query fragment must not occur identically in a retained reference.
    # Test seven-residue prefixes first to avoid searching the whole list for each sequence.
    prefixes={}
    for fragment in fragments:prefixes.setdefault(fragment[:7],[]).append(fragment)
    def has_fragment(s):
        for i in range(len(s)-59):
            k=s[i:i+7]
            if k in prefixes and s[i:i+60] in fragments:return True
        return False
    counts=Counter()
    with gzip.open(V/'heldout.faa.gz','xt',compresslevel=2) as dest:
        for h,s in proteins(reference):
            acc,tid,desc,org,gn,_=parse_header(h)
            path=tree.path(tid)
            if not path: counts['missing_lineage']+=1
            elif genera.intersection(path) or org.split()[0] in [v[0] for v in ORIGINS.values()]:
                counts['genus_excluded']+=1
            elif s in peptides or has_fragment(s): counts['sequence_excluded']+=1
            else:
                dest.write('>'+h+'\n'+s+'\n')
                counts['kept']+=1
    meta=dict(assemblies=original,genera=sorted(genera),excluded_or_retained=counts,
        seed=seed,records=len(samples),n_loci=len(peptides),fasta=digest(V/'queries.fa'),
        truth=digest(V/'truth.tsv'),search_panel=digest(V/'heldout.faa.gz'),
        full_panel=digest(reference),nodes=digest(TAX/'nodes.dmp'),merged=digest(TAX/'merged.dmp'))
    with (V/'challenge.json').open('x') as f:json.dump(meta,f,indent=2)
    if previous:
        with gzip.open(V/'heldout.faa.gz','rt') as combined,gzip.open(V/'base.faa.gz','xt',compresslevel=2) as base:
            keep=False
            for line in combined:
                if line.startswith('>'):keep=line.startswith('>sp|')
                if keep:base.write(line)
        b=V/'baseline'
        b.mkdir()
        for name in ['truth.tsv','queries.fa']:
            (b/name).write_bytes((V/name).read_bytes())
        meta['search_panel']=digest(V/'base.faa.gz')
        meta['full_panel']=digest(I/'swissprot.faa.gz')
        meta['excluded_or_retained']={'description':'reviewed subset after exclusion'}
        with (b/'challenge.json').open('x') as f:json.dump(meta,f,indent=2)
    print('challenge',len(samples),counts,flush=True)
if __name__=='__main__':main()
