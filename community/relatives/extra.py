"""Follow-up with an independent S. marinoi genome as an extra competitor."""
from data import *
import shutil,subprocess

def extra(inputs,panel,out):
    e,=list(read(HERE7/'extra.tsv'))
    sample=e['sample']
    require(all(x['sample']!=sample for x in read(HERE7/'sources.tsv')),'Repeated sample')
    genome=inputs/e['assembly']/'genomic.fna.gz'
    if not genome.exists():
        name=e['url'].rstrip('/').split('/')[-1]
        genome.parent.mkdir(exist_ok=True,parents=True)
        subprocess.run(['curl','-fsSL','--connect-timeout','8','--max-time','100','-o',str(genome),
                        e['url']+name+'_genomic.fna.gz'],check=True)
    require(hashlib.md5(genome.read_bytes()).hexdigest()=='81ce37244524bdd280bb74cf3b81125d','Genome checksum')
    with staging(out) as d:
        for name in ['species.tsv','reference.fa']:shutil.copyfile(panel/name,d/name)
        with (d/'reference.fa').open('a') as f:
            for k,s in sequences(genome):f.write('>'+k+' taxid='+e['species']+'\n'+s+'\n')
        with (d/'species.tsv').open('a') as f:
            f.write('\t'.join(e[k] for k in ['species','genus','lineage','sample','assembly'])+'\n')

def compare(comp,add,out):
    rows=list(read(comp/'predictions.tsv'))
    a=list(read(add/'profile/catalog.tsv'))
    b=list(read(add/'summary/transcripts.tsv'))
    require(len(rows)==len(a)==len(b)==4880,'Queries')
    table=[]
    for r,x,y in zip(rows,a,b):
        require(r['id']==x['transcript_id']==y['transcript_id'] and all(r[f]==x[f] for f in ['expanded','channel','recovery_only']),'Inconsistent')
        previous=x['species_taxid'] if x['channel']=='primary' else ''
        call=y['species_candidate_taxid']
        require(not call or previous==call,'Bypass')
        table.append([r['id'],previous,call,x['species_reason'],y['species_status']])
    write_tsv(out,'id plus_legacy plus_screened prior_status new_status'.split(),table)

if __name__=='__main__':
    (extra if sys.argv[1]=='add' else compare)(*map(Path,sys.argv[2:]))
