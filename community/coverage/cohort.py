"""Pair published counts with the exact host and symbiont references before classification."""
from build_panel import *
import gzip, hashlib, math, re
from envrna import sequences,write_tsv
from collections import defaultdict
GEO='https://ftp.ncbi.nlm.nih.gov/geo/series/'
FILES={
'MI.gz':GEO+'GSE72nnn/GSE72763/suppl/GSE72763_MI_transcriptome.fasta.gz',
'aten.gz':'http://aten.reefgenomics.org/download/aten_0.11.maker_post_001.transcripts.fasta.gz'}
TABLES={'host':'GSE145030_RSEM.isoform.Rawcounts.coral.matrix.gz',
        'alga':'GSE145030_express_Symbiontgenes_rawCounts.matrix.gz'}
FILES.update({v:GEO+'GSE145nnn/GSE145030/suppl/'+v for v in TABLES.values()})
SAMPLES=[str(h)+'hrSym_'+str(n) for h in [48,72] for n in [1,2,3]]
def read_study(root,tree):
    hashes=de.load(HERE/'downloads.json')
    for name,url in FILES.items():require(digest(root/name)==hashes[name]['sha256'] and hashes[name]['url']==url,'Source mismatch')
    require(hashlib.md5((root/'aten.gz').read_bytes()).hexdigest()=='e71a782f9d80d2ea43cea1fee234860c','Host FASTA')
    for kind,name,t in [('host','aten.gz',70783),('alga','MI.gz',2562237)]:
        seq={}
        for k,s in sequences(root/name):
            require(k not in seq,'Duplicate sequence ID')
            seq[k]=s
        with gzip.open(root/TABLES[kind],'rt') as f:
            reader=csv.reader(f,delimiter='\t')
            cols=next(reader)
            require(len(set(cols))==len(cols) and not cols[0],'Column names')
            ix=[cols.index(k) for k in SAMPLES]
            seen=set()
            for row in reader:
                k=row[0]
                require(k in seq and k not in seen and len(cols)==len(row),'Unmatched, repeated or ragged ID')
                seen.add(k)
                values=[row[j] for j in ix]
                require(all(math.isfinite(float(v)) and float(v)>=0 for v in values),'Invalid counts')
                yield kind,k,t,seq[k],values
            require(len(seen)==(25393 if kind=='host' else 119820),'Incomplete matrix')

def blind(d,tax,marine,extra,out,n=6):
    tree=de.Tree(tax)
    rows=[]
    labels=[]
    counts=[]
    totals=Counter()
    def add(k,s,kind,ref,t):
        require(len(s)>0 and re.fullmatch('[ACGTRYSWKMBDHVN]+',s),'Invalid sequence')
        rows.append((k,s))
        labels.append([k,kind,ref,t,tree.label(t),*[tree.ancestor(t,r) or '' for r in ['order','class','phylum']],len(s),hashlib.sha256(s.encode()).hexdigest()])
    for kind,ref,t,s,values in read_study(d,tree):
        totals[kind]+=1
        if sum(round(float(x))>=10 for x in values)<3:continue
        k='q'+hashlib.sha256(('cov1/'+ref).encode()).hexdigest()[:20]
        add(k,s,kind,ref,t)
        counts.append([k,*values])
    for r in read(HERE/'sources.tsv'):
        if r['role']!='holdout':continue
        pool={}
        for loc,key,acc,s,aa in coding(d,r):
            if loc not in pool:pool[loc]=(acc,s)
        picks=sorted(pool.items(),key=lambda x:hashlib.sha256(('blind-10/'+x[0]).encode()).digest())[:400]
        require(len(picks)==400,'Holdout size')
        for locus,(acc,s) in picks:
            add('b'+hashlib.sha256(acc.encode()).hexdigest()[:20],s,'holdout',acc,int(r['taxid']))
    for path,meta in [(marine,'sample.json'),(extra,'enriched.json')]:
        m=de.load(HERE.parent/'field/evidence'/meta)
        require(digest(path)==m.get('products',m.get('outputs'))['query.fa'],'Marine draw')
        rows.extend(sequences(path))
    require(len({k for k,s in rows})==len(rows),'Repeated ID')
    with staging(out) as tmp:
        write_tsv(tmp/'labels.tsv','id source reference taxid lineage order class phylum nt sha256'.split(),labels)
        write_tsv(tmp/'counts.tsv',['id',*SAMPLES],counts)
        write_tsv(tmp/'samples.tsv',['sample','condition'],[[s,s.split('Sym')[0]] for s in SAMPLES])
        stats=[]
        # Partition by total bases so every block contains both sources at random.
        shards=[[] for _ in range(n)]
        sizes=[0]*n
        for k,s in sorted(rows,key=lambda x:(-len(x[1]),x[0])):
            i=min(range(n),key=sizes.__getitem__)
            sizes[i]+=len(s)
            shards[i].append((k,s))
        for i,shard in enumerate(shards):
            p=tmp/('query'+str(i)+'.fa')
            p.write_text(''.join('>'+k+'\n'+s+'\n' for k,s in shard))
            stats.append(dict(shard=i,records=len(shard),bases=sizes[i],sha256=digest(p)))
        de.save(tmp/'cohort.json',dict(queries=len(rows),raw=totals,kept=Counter(r[1] for r in labels),
            parts=stats,outputs={p.name:digest(p) for p in tmp.iterdir()}))
        print(len(rows),sizes,totals,Counter(r[1] for r in labels))
if __name__=='__main__':blind(*map(Path,sys.argv[1:]))
