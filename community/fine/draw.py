"""Pair 16 public shoot libraries with unambiguous TAIR10 coding sequences, then add held-out controls."""
from panel import *
import gzip,hashlib,re,math
from envrna import write_tsv,sequences
from collections import defaultdict,Counter
def sha(k):return hashlib.sha256(k.encode()).hexdigest()
def tag(tree,t):return [t,tree.label(t),*[tree.ancestor(t,k) or '' for k in de.RANKS]]
def build(inputs,hs2,controls,tax,out):
    tree=de.Tree(tax)
    sources=de.load(HERE/'inputs.json')
    for k,v in sources.items():require(digest(inputs/k)==v['sha256'],'Changed input '+k)
    soft=gzip.open(inputs/'GSE297489.soft.gz','rt').read()
    meta=[]
    for block in soft.split('^SAMPLE = ')[1:]:
        h=re.search(r'^!Sample_title = ([WE])6d_rep([1-8])$',block,re.M)
        if not h:continue
        sample=block.splitlines()[0]
        ident=re.findall(r'^!Sample_description = (g[0-9]+)$',block,re.M)
        condition='water' if h.group(1)=='W' else 'ethanol'
        require(len(ident)==1 and 'treatment: '+condition+'_pretreatment_6d' in block,'Sample metadata')
        meta.append([sample,condition,h.group(0).split(' = ')[1],ident[0]])
    require([r[3] for r in meta]==['g'+str(i) for i in range(209,225)] and len({r[0] for r in meta})==16,'Bad samples')
    cds=defaultdict(list)
    for h,s in proteins(inputs/'tair.gz'):
        key=re.search(r'\[locus_tag=(AT[1-5]G\d+)\]',h)
        if key:cds[key[1]].append((h,s))
    counts=[]
    labels=[]
    records=[]
    audit=Counter()
    def add(k,name,gene,iso,seq,t):
        require(re.fullmatch('[ACGTRYSWKMBDHVN]+',seq) and tree.path(t),'Bad sequence or taxonomy')
        records.append((k,seq))
        labels.append([k,name,sha(gene),sha(iso),*tag(tree,t),len(seq),sha(seq)])
    with gzip.open(inputs/'plants.gz','rt') as f:
        rd=csv.reader(f,delimiter='\t')
        h=next(rd)
        ix=[h.index(v[3]) for v in meta]
        seen=set()
        for row in rd:
            k=row[0]
            require(k not in seen and len(row)==len(h),'Duplicate or ragged plant record')
            seen.add(k)
            x=[int(row[j]) for j in ix]
            require(min(x)>=0,'Negative count')
            if sum(i>=10 for i in x)<8:audit['low_count']+=1;continue
            if len(cds[k])!=1:audit['no_unique_nuclear_CDS']+=1;continue
            head,seq=cds[k][0]
            if any(z in head for z in ('[partial','[pseudo','[exception','[transl_except','<','>')) or len(seq)%3 or not re.fullmatch('ATG[ACGT]+(TAG|TGA|TAA)',seq):
                audit['incomplete']+=1;continue
            ident='a'+sha('plant|'+k)[:20]
            add(ident,'TAIR',k,head.split()[0],seq,3702)
            counts.append([ident,*x])
            audit['kept']+=1
        require(len(seen)==27416 and sum(audit.values())==len(seen),'TAIR totals')
    with staging(out) as w:
        write_tsv(w/'samples.tsv',['sample','condition'],[r[:2] for r in meta])
        write_tsv(w/'design.tsv',['sample','condition','title','field'],meta)
        write_tsv(w/'counts.tsv',['id',*[r[0] for r in meta]],counts)
        hd='id source gene_sha256 isoform_sha256 taxid lineage genus family order class phylum nt sha256'.split()
        for r,seq in zip(read(hs2/'labels.tsv'),sequences(hs2/'query.fa')):
            require(list(r)==hd and r['id']==seq[0] and r['sha256']==sha(seq[1]) and list(r.values())[4:11]==list(map(str,tag(tree,2675547))),'HS2 linkage')
            labels.append(list(r.values()))
            records.append(seq)
        require(len(records)==len(counts)+8606 and [k for k,s in records[len(counts):]]==[r['id'] for r in read(hs2/'counts.tsv')],'HS2 size')
        prior={r['locus'] for r in read(HERE.parent/'lineage/evidence/truth.tsv')}
        for r in read(HERE.parent/'lineage/sources.tsv'):
            if r['assembly'] not in ('GCA_030268105.1','GCA_964019345.2','GCA_059731425.1','GCA_036939815.2'):continue
            genes={}
            for gene,ident,acc,seq,aa in coding(controls,r):
                if gene not in prior:genes.setdefault(gene,(acc,seq))
            require(len(genes)>=400,'Controls missing')
            for gene in sorted(genes,key=lambda k:sha('fine-v1|'+k))[:400]:
                acc,seq=genes[gene]
                add('x'+sha(acc)[:20],'control',gene,acc,seq,int(r['taxid']))
        require(len(records)==len(counts)+8606+1600==len(set(k for k,s in records)),'Controls or key duplication')
        write_tsv(w/'labels.tsv',hd,labels)
        bins=[[] for _ in range(4)]
        lengths=[0]*len(bins)
        for k,s in sorted(records,key=lambda x:(-len(x[1]),x[0])):
            i=min(range(len(bins)),key=lengths.__getitem__)
            bins[i].append((k,s))
            lengths[i]+=len(s)
        for i,part in enumerate(bins):
            (w/f'q{i}.fa').write_text(''.join('>'+k+'\n'+s+'\n' for k,s in part))
        de.save(w/'draw.json',dict(audit=audit,queries=len(records),bases=lengths,files={p.name:digest(p) for p in w.iterdir()}))
        print(audit,len(records),lengths)
if __name__=='__main__':build(*map(Path,sys.argv[1:]))
