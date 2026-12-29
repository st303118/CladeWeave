"""Check the provenance of the two reference searches and subset by sample availability."""
from build_panel import *
import guarded,hashlib,shutil
from itertools import zip_longest
from envrna import write_tsv
F=HERE.parent/'field'/'evidence'
FOCAL={'order':'89954','class':'2864','phylum':'6073'}

def labels(cohort):
    for r in read(cohort/'labels.tsv'):yield r
    for k,f in [('tara','labels.tsv'),('enriched','order_labels.tsv')]:
        for r in read(F/f):yield dict(r,source=k)

def collect(cohort,d,taxonomy,out):
    parts=de.load(cohort/'cohort.json')
    for name,h in parts['outputs'].items():require(digest(cohort/name)==h,name)
    panel=de.load(d/'panel/panel.json')
    require(panel['sources']==digest(HERE/'sources.tsv'),'Source panel changed')
    ids={r['id']:r for r in labels(cohort)}
    require(len(ids)==parts['queries'],'Bad labels')
    allrows={}
    original={}
    checks=[]
    taxonomy_ids=None
    for part in parts['parts']:
        i=str(part['shard'])
        q=cohort/('query'+i+'.fa')
        n=part['records']
        folder=d/('search'+i)
        prof=folder/'profile'
        paths=folder/'ranks'
        m=de.load(paths/'run.json')
        rec=de.load(prof/'origin.json')
        modes=de.load(folder/'modes.json')
        require(m['queries']==n==rec['queries'] and digest(q)==part['sha256']==m['fasta']==rec['inputs']['fasta']
                and m['profile']==digest(prof/'origin.json') and m['source']==digest(ROOT/'lineage_de.py')
                and rec['outputs']['catalog.tsv']==digest(prof/'catalog.tsv'),'Search provenance')
        require(set(modes)=={a+'_'+k for a in ('base','broad') for k in ('alveolates','stramenopiles','exploratory')},'Wrong mode set')
        for arm in ('base','broad'):
            run=folder/arm/'run.json'
            meta=de.load(run)
            require(meta['mode']=='both' and meta['target']=='alveolates' and meta['search']['transcripts']==n
                    and meta['db']['source_sha256']==panel['outputs'][arm+'.faa']
                    and meta['nt_search']['reference']==panel['outputs'][arm+'.fna']
                    and meta['input_sha256']['fasta']==m['fasta'] and digest(run)==rec['inputs'][arm],'Incorrect panel')
            for k,v in modes.items():
                if k.startswith(arm+'_'):
                    require(v['checked']==n and v['run']==digest(run) and v['lineages']==modes[arm+'_exploratory']['lineages'],'Mode mismatch')
        list(de.labels(paths,'class','exploratory',None))
        taxonomy_ids=taxonomy_ids or m['taxonomy']
        require(m['taxonomy']==taxonomy_ids,'Taxonomy mismatch')
        for (k,s),r,p in zip_longest(de.sequences(q),read(paths/'assignments.tsv'),read(prof/'catalog.tsv')):
            require(k==p['transcript_id']==r['id'] and k not in allrows and ids[k]['sha256']==hashlib.sha256(s.encode()).hexdigest(),'Unexpected ID or sequence')
            require(p['expanded']==r['lineage'] and p['recovery_only']==r['recovery_only'] and p['channel']==r['channel'],'Channel mismatch')
            original[k]=p['original']
            allrows[k]=r
        checks.append(dict(search=m,profile=rec,modes=modes))
    require(allrows.keys()==ids.keys(),'Incomplete calls')
    with de.staging(out) as temp:
        work=temp/'standard'
        work.mkdir()
        write_tsv(work/'assignments.tsv',de.FIELDS,(allrows[k].values() for k in ids))
        write_tsv(temp/'baseline.tsv',['id','lineage'],([k,original[k]] for k in ids))
        de.save(temp/'shards.json',checks)
        de.save(work/'run.json',dict(version=de.VERSION,queries=len(ids),output=digest(work/'assignments.tsv'),taxonomy=taxonomy_ids,
            fasta=digest(cohort/'cohort.json'),shards=digest(temp/'shards.json')))
        guarded.apply(work,taxonomy,temp/'guarded')
        data=temp/'input'
        data.mkdir()
        for name in ['counts.tsv','samples.tsv']:shutil.copyfile(cohort/name,data/name)
        chosen=[k for k,r in ids.items() if r['source'] in ('host','alga')]
        require(chosen==[r['id'] for r in read(data/'counts.tsv')],'Study counts')
        write_tsv(data/'sources.tsv',['id','source',*FOCAL],([k,ids[k]['source'],*[ids[k][r] for r in FOCAL]] for k in chosen))
        for arm in ('standard','guarded'):
            lookup={r['id']:r for r in read(temp/arm/'assignments.tsv')}
            a=data/arm
            a.mkdir()
            write_tsv(a/'assignments.tsv',de.FIELDS,(lookup[k].values() for k in chosen))
            de.save(a/'run.json',dict(version=de.VERSION,queries=len(chosen),output=digest(a/'assignments.tsv'),
                source=digest(temp/arm/'run.json'),design=digest(data/'sources.tsv')))
            list(de.labels(a,'class','exploratory',None))
            for rank,g in FOCAL.items():
                print(arm,rank,g,sum(lookup[k][rank]==g for k in chosen))
if __name__=='__main__':collect(*map(Path,sys.argv[1:]))
