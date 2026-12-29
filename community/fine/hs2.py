"""Extract single-isoform Chlorella HS2 genes from the public GSE146789 deposit."""
import argparse,csv,gzip,hashlib,json,math,re,subprocess
from pathlib import Path
from collections import Counter

URL='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/GSE146789/'
ARCHIVE={
    'soft/GSE146789_family.soft.gz':'850dc2b2c9a899bb7098f94024748ab4d45cd182680ebd268a9a4208acc516ff',
    'suppl/GSE146789_RSEM_raw_gene_count_matrix.tsv.gz':'734c9971fd142727281ef6f3bcacb0791c91fc5a6b2543cf7fae6e433d394631',
    'suppl/GSE146789_trinity_chlorella_hs2_transcriptome.fasta.gz':'35d8c832197ae2f943e82abfeb14370a34849a64485ce683bded07d4416a275b',
}
RANKS=['taxid','lineage','genus','family','order','class','phylum']
SOURCE=[2675547,'green_plants',3071,35461,35460,75966,3041]
def require(ok,why):
    if not ok:raise ValueError(why)
def digest(s):return hashlib.sha256(s.encode('ascii')).hexdigest()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def inputs(folder,download):
    for name,h in ARCHIVE.items():
        p=folder/Path(name).name
        if download and not p.exists():
            folder.mkdir(exist_ok=True,parents=True)
            temp=p.with_suffix('.part')
            with temp.open('xb') as f:
                subprocess.run(['curl','-fsSL','--max-time','150','--connect-timeout','10',URL+name],check=True,stdout=f,timeout=165)
            require(sha(temp)==h,'Unexpected download '+name)
            temp.rename(p)
        require(sha(p)==h,'Unexpected archive '+name)
        yield p
def tsv(path,fields,rows):
    with path.open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)
def series(p):
    with gzip.open(p,'rt') as f:meta=f.read()
    by_title={}
    for block in meta.split('^SAMPLE = ')[1:]:
        def one(field):
            values=re.findall('^!Sample_'+field+' = (.*)$',block,re.M)
            require(len(values)==1,field)
            return values[0]
        title=one('title')
        accession=block.splitlines()[0]
        tag=re.findall('^!Sample_description = (TN[0-9A-Z-]+)$',block,re.M)
        require(title not in by_title and len(tag)==1 and one('taxid_ch1')==str(SOURCE[0]),'Bad library label')
        by_title[title]=(accession,tag[0])
    require(len(by_title)==12 and len({x[1] for x in by_title.values()})==12,'Sample count')
    chosen=[]
    for water,condition in [('F','freshwater'),('M','marine')]:
        for i in range(1,4):
            name=f'{water}-E-{i}'
            gsm,col=by_title[name]
            chosen.append([gsm,condition,name,col])
    require([k[0] for k in chosen]==['GSM4407021','GSM4407030','GSM4407029','GSM4407022','GSM4407024','GSM4407023'],'Sample order')
    return chosen
def genes(p,columns):
    with gzip.open(p,'rt') as f:
        reader=csv.reader(f,delimiter='\t')
        field=next(reader)
        require(len(field)==len(set(field))==13 and field[0]=='','RSEM header')
        ix=[field.index(s) for s in columns]
        totals=[0.]*6
        selected={}
        all_ids=set()
        for r in reader:
            name=r[0]
            require(name and name not in all_ids and len(r)==13,'Bad RSEM gene')
            all_ids.add(name)
            counts=[r[i] for i in ix]
            values=list(map(float,counts))
            require(all(math.isfinite(x) and x>=0 for x in values),'Bad estimate')
            totals=[x+y for x,y in zip(totals,values)]
            if sum(round(x)>=10 for x in values)>=3:selected[name]=counts
    return all_ids,selected,[round(n,2) for n in totals]
def isoforms(p):
    with gzip.open(p,'rt') as f:
        key=None
        seen=set()
        for line in f:
            if line.startswith('>'):
                if key is not None:
                    s=''.join(seq)
                    require(len(s)==nt and re.fullmatch('[ACGT]+',s),'Bad sequence')
                    yield gene,key,s
                key=line[1:].split()[0]
                m=re.fullmatch(r'(.+)_i[0-9]+',key)
                require(m and key not in seen,'Invalid isoform')
                gene=m[1]
                seen.add(key)
                nt=int(line.split()[1].split('=')[1])
                seq=[]
            else:seq.append(line.strip())
        s=''.join(seq)
        require(len(s)==nt and re.fullmatch('[ACGT]+',s),'Bad final sequence')
        yield gene,key,s
def build(folder,out,download=False):
    soft,matrix,fasta=inputs(folder,download)
    pick=series(soft)
    ids,keep,totals=genes(matrix,[v[3] for v in pick])
    copies=Counter()
    available={}
    for gene,key,seq in isoforms(fasta):
        copies[gene]+=1
        if gene in keep:
            if copies[gene]==1:available[gene]=(key,seq)
            else:available.pop(gene,None)
    require(copies.keys()==ids and len(ids)==57640 and sum(copies.values())==103539,'Gene to sequence mismatch')
    require(len(available)==8606 and len(keep)==16281,'Selection mismatch')
    out.mkdir(exist_ok=True,parents=True)
    rows=[]
    labels=[]
    with (out/'query.fa').open('x') as dest:
        for gene,(ref,s) in sorted(available.items()):
            code='b'+digest('hs2/'+ref)[:20]
            dest.write('>'+code+'\n'+s+'\n')
            rows.append([code,*keep[gene]])
            labels.append([code,'HS2',digest(gene),digest(ref),*SOURCE,len(s),digest(s)])
    require(len({x[0] for x in rows})==len(rows),'Repeated ID')
    tsv(out/'samples.tsv',['sample','condition'],[v[:2] for v in pick])
    tsv(out/'design.tsv',['sample','condition','title','RSEM_column','pre_filter_sum'],[v+[n] for v,n in zip(pick,totals)])
    tsv(out/'counts.tsv',['id',*[v[0] for v in pick]],rows)
    tsv(out/'labels.tsv',['id','source','gene_sha256','isoform_sha256',*RANKS,'nt','sha256'],labels)
    report=dict(study='GSE146789',DOI='10.1002/fes3.267',source_taxon='Chlorella sp. HS2',contrast='Marine versus freshwater, exponential growth (day 4)',
        caveat='Reported source organism. The deposited transcriptome includes potential contaminants. Sequence origin and DE truth are unknown.',
        downloads={URL+k:v for k,v in ARCHIVE.items()},genes=len(ids),transcripts=sum(copies.values()),
        singleton=sum(n==1 for n in copies.values()),eligible=len(keep),excluded_multiple=len(keep)-len(rows),kept=len(rows),
        nt=sum(r[-2] for r in labels),outputs={k:sha(out/k) for k in ['query.fa','counts.tsv','samples.tsv','labels.tsv','design.tsv']})
    with (out/'hs2.json').open('x') as f:json.dump(report,f,indent=2,sort_keys=True)
    print(len(rows),report['nt'])
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--inputs',dest='folder',required=True,type=Path)
    cli.add_argument('--out',required=True,type=Path)
    cli.add_argument('--download',action='store_true')
    build(**vars(cli.parse_args()))
