"""Blind four composition tests. Remove the source taxa and exact test material."""
from pathlib import Path
from collections import defaultdict,Counter
import sys,itertools,hashlib,json,csv,random,re
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from panels import assemblies,input_file
from taxonomy import Taxonomy
from envrna import write_tsv,sequences
from search import require,staging,digest,parse_header,proteins

CODE=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),
              'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
EXPECTED={2769:'Rhodophyta',296543:'stramenopiles',28985:'fungi',6239:'animals',
          7091:'animals',5786:'amoebozoans',70448:'green_plants',4555:'green_plants',
          3075:'green_plants',280463:'haptophytes',431895:'outside'}
# Two congeneric tests retain a different species in the same genus. Others exclude the genus.
CLOSE={5786,70448}
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def tr(s):return ''.join(CODE[s[i:i+3]] for i in range(0,len(s),3))

def exclude(words,step,seed):
    # At least one grid point lies in the first step positions of every exact word.
    index=defaultdict(list)
    for word in words:
        require(len(word)>=step+seed,'Word too short')
        for off in range(step):
            index[word[off:off+seed]].append((off,word))
    def contains(s):
        for i in range(0,len(s)-seed+1,step):
            for j,w in index.get(s[i:i+seed],()):
                if i>=j and s.startswith(w,i-j):return True
        return False
    return contains

def main(inputs,production,tax,out,previous=None,extra=None,*,fresh=False):
    tree=Taxonomy(tax/'nodes.dmp',tax/'merged.dmp')
    rng=random.Random(2781315 if fresh else 356971 if not previous else 810363)
    omit=set()
    if fresh:
        require(previous and not extra, 'Provide two earlier sets and an already extended panel')
        for name in ('first','second'):
            with (previous/name/'truth.tsv').open() as f:
                loci={(int(r['taxid']),r['locus']) for r in csv.DictReader(f,delimiter='\t')}
            require(len(loci)==3150 and not omit.intersection(loci),'Earlier test sets overlap')
            omit.update(loci)
    elif previous:
        with (previous/'truth.tsv').open() as f:
            omit={(int(r['taxid']),r['locus']) for r in csv.DictReader(f,delimiter='\t')}
        require(len(omit)==3150,'Bad discovery test')
    excluded=set()
    picked=set()
    words=set()
    peptides=set()
    rows=[]
    source={}
    def add(sample,s,source_id,tid,locus,acc,label):
        if rng.randrange(2):s=rc(s)
        key=hashlib.sha256(str(rng.getrandbits(128)).encode()).hexdigest()[:18]
        rows.append((key,s,sample,source_id,tid,locus,acc,label))
    for e in assemblies():
        tid=int(e['taxid'])
        if tid not in EXPECTED:continue
        group=EXPECTED[tid]
        require((tree.label(tid) or 'outside')==group,'Unexpected label '+str(tid))
        genus,=set(tree.path(tid))&tree.genera
        cut=tid if tid in CLOSE else genus
        excluded.add(cut)
        path=input_file(inputs,e,'cds_from_genomic.fna')
        source[tid]=dict(name=e['organism'],assembly=e['assembly'],sha256=digest(path),exclude=cut)
        pool=[]
        for h,s in proteins(path):
            loc=re.search(r'GeneID:(\d+)',h) or re.search(r'\[locus_tag=([^\]]+)\]',h)
            acc=re.search(r'\[protein_id=((?:XP|NP)_\d+\.\d+)\]',h)
            if not loc or not acc or '<' in h or '>' in h or not 300<=len(s)<=6000:continue
            if len(s)%3 or not s.startswith('ATG') or not re.fullmatch('[ACGT]+',s):continue
            pool.append((loc[1],acc[1],s))
        rng.shuffle(pool)
        plan=['outside']*200 if group=='outside' else (['balanced']*200+
             ['rare']*((5 if tid==2769 else 55)*(10 if fresh else 1))+['absent']*(0 if tid==2769 else 50))
        plan.reverse()
        for loc,acc,s in pool:
            if (tid,loc) in picked or (tid,loc) in omit:continue
            pep=tr(s)
            if pep[-1]!='*' or '*' in pep[:-1] or pep in peptides:continue
            offset=rng.randrange(len(pep)-60)
            frag=s[3*offset:3*offset+180]
            if tr(frag) in words:continue
            words.add(tr(frag))
            peptides.add(pep)
            picked.add((tid,loc))
            sample=plan.pop()
            add(sample,s,e['assembly'],tid,loc,acc,group)
            if sample=='balanced':
                add('short',frag,e['assembly'],tid,loc,acc,group)
                add('shuffled',''.join(rng.sample(frag,len(frag))),e['assembly'],tid,loc,acc,'control')
            if not plan:break
        require(not plan,'Insufficient sequences '+str(tid)+' '+str(len(pool)))
    require(len(picked)==(7650 if fresh else 3150) and len(rows)==(11650 if fresh else 7150) and len(set(r[0] for r in rows))==len(rows),'Challenge size')
    rng.shuffle(rows)
    with staging(out) as stage:
        write_tsv(stage/'truth.tsv',['id','sample','assembly','taxid','locus','accession','origin'],
                  ([r[0]]+list(r[2:]) for r in rows))
        with (stage/'queries.fa').open('w') as f:
            for r in rows:f.write('>'+r[0]+'\n'+r[1]+'\n')
        # Every full CDS has one reserved 60-aa word. Masking it also removes full duplicates.
        aa_mask=exclude(words,29,9)
        dna_words={r[1] for r in rows if r[2] in ('short','shuffled')}
        dna_words.update(r[1][:180] for r in rows if r[2] not in ('short','shuffled'))
        nt_mask=exclude(dna_words|{rc(s) for s in dna_words},80,15)
        counts=Counter()
        for typ in ['faa','fna']:
            with (stage/('panel.'+typ)).open('w') as f:
                for h,s in proteins(production/('panel.'+typ)):
                    taxid=parse_header(h)[1] if typ=='faa' else int(h.split('taxid=')[1])
                    path=tree.path(taxid)
                    if not path or excluded.intersection(path):counts[typ+'_taxon']+=1
                    elif (aa_mask if typ=='faa' else nt_mask)(s):counts[typ+'_exact']+=1
                    else:
                        counts[typ+'_kept']+=1
                        f.write('>'+h+'\n'+s+'\n')
        if extra:
            import shutil
            shutil.copyfile(stage/'panel.faa',stage/'legacy.faa')
            existing={parse_header(h)[0] for h,_ in proteins(stage/'legacy.faa')}
            with (stage/'panel.faa').open('a') as f:
                for h,s in proteins(extra):
                    acc,tid,*_=parse_header(h)
                    path=tree.path(tid)
                    require(acc not in existing,'Duplicate supplementary accession')
                    existing.add(acc)
                    if not path or excluded.intersection(path): counts['extra_taxon']+=1
                    elif aa_mask(s):counts['extra_exact']+=1
                    else:
                        counts['faa_kept']+=1
                        counts['extra_kept']+=1
                        f.write('>'+h+'\n'+s+'\n')
        receipt=dict(excluded=sorted(excluded),sources=source,counts=counts,loci=len(picked),
                     omitted_loci=len(omit),extension_sha256=digest(extra) if extra else None,
                     output_sha256={p.name:digest(p) for p in stage.iterdir()})
        (stage/'challenge.json').write_text(json.dumps(receipt,indent=2))
        print(counts)
if __name__=='__main__':
    fresh=sys.argv[-1]=='--fresh'
    main(*map(Path,sys.argv[1:-1] if fresh else sys.argv[1:]),fresh=fresh)
