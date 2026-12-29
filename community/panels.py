"""Build co-versioned protein and nucleotide panels from public RefSeq assemblies."""
from pathlib import Path
import sys, argparse, csv, json, re, gzip, hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from search import proteins,parse_header,digest,require,staging
from envrna import sequences
from fetch import PLAN

def assemblies():
    with PLAN.open() as f: return list(csv.DictReader(f,delimiter='\t'))

def input_file(root,entry,kind):
    folder=root/entry['assembly']
    source=folder/(kind+'.gz')
    target=entry['url'].strip('/').split('/')[-1]+'_'+kind+'.gz'
    md5=[r.split()[0] for r in (folder/'md5checksums.txt').read_text().splitlines()
         if r.endswith(' ./'+target)]
    require(md5==[hashlib.md5(source.read_bytes()).hexdigest()],'Bad RefSeq input '+target)
    return source

def build(inputs,base,out):
    with staging(out) as stage:
        receipt={'base':digest(base),'plan':digest(PLAN),'sources':{}}
        n=0
        accessions=set()
        with (stage/'panel.faa').open('w') as aa, (stage/'panel.fna').open('w') as nt:
            for h,s in proteins(base):
                a=parse_header(h)[0]
                require(a not in accessions,'Duplicate '+a)
                accessions.add(a)
                aa.write('>'+h+'\n'+s+'\n')
            receipt['base_proteins']=len(accessions)
            for e in assemblies():
                if e['use']!='reference': continue
                tid=e['taxid']
                ref=input_file(inputs,e,'protein.faa')
                nuc=input_file(inputs,e,'cds_from_genomic.fna')
                before=len(accessions),n
                for h,s in proteins(ref):
                    a,title=h.split(' ',1)
                    require(a not in accessions,'Duplicate '+a)
                    accessions.add(a)
                    title=title.rsplit(' [',1)[0]
                    aa.write(f">ref|{a}|{tid} {title} OS={e['organism']}\n{s}\n")
                for h,s in proteins(nuc):
                    if len(s)<100:continue
                    n+=1
                    nt.write('>'+e['assembly']+':'+h.split()[0]+' taxid='+tid+'\n'+s+'\n')
                receipt['sources'][e['assembly']]=dict(taxid=tid,protein=digest(ref),cds=digest(nuc),
                    protein_count=len(accessions)-before[0],cds_count=n-before[1])
        receipt.update(proteins=len(accessions),nucleotides=n,aa=digest(stage/'panel.faa'),nt=digest(stage/'panel.fna'))
        (stage/'panel.json').write_text(json.dumps(receipt,indent=2))
        print(len(accessions),n)
if __name__=='__main__':build(*map(Path,sys.argv[1:]))
