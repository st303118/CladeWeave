"""Join the four search partitions by exact sequence ID. Keep study count matrices separate."""
from panel import *
import fine_rank as fr
import shutil,hashlib
from envrna import write_tsv

ARMS=('far','near')
RULES=('standard','fine')
def export(path,rows):
    record=next(iter(rows.values()))
    write_tsv(path,list(record),([v[k] for k in record] for v in rows.values()))

def collect(receipts,draw,hs2,out,variant='fine'):
    info=de.load(draw/'draw.json')
    second=de.load(hs2/'hs2.json')
    for root,files in [(draw,info['files']),(hs2,second['outputs'])]:
        require(all(digest(root/k)==v for k,v in files.items()),'Study inputs changed')
    truth={r['id']:r for r in read(draw/'labels.tsv')}
    require(len(truth)==info['queries']==17872,'Unexpected size')
    panel=de.load(receipts/'panel/build.json')
    with staging(out) as dest:
        for name,path in [('draw.json',draw),('labels.tsv',draw),('hs2.json',hs2),('build.json',receipts/'panel')]:
            shutil.copyfile(path/name,dest/name)
        for study,path in [('TAIR',draw),('HS2',hs2)]:
            d=dest/study
            d.mkdir()
            for k in ('counts.tsv','design.tsv','samples.tsv'):shutil.copyfile(path/k,d/k)
            require([r['id'] for r in read(d/'counts.tsv')]==[i for i,r in truth.items() if r['source']==study],'Study mismatch')
        for arm in ARMS:
            d=dest/arm
            d.mkdir()
            cert=receipts/('check_'+arm)/'nested.json'
            cn=de.load(cert)
            require(not cn['exact_dna'] and cn['queries']==[info['files'][f'q{i}.fa'] for i in range(4)],'Unexpected exact DNA match or changed query set')
            for ext,c in cn['arms'].items():
                require([c['base'],c['expanded']]==[panel['outputs'][k+'.'+ext] for k in ('base',arm)],'Panel mismatch')
            shutil.copyfile(cert,d/'nested.json')
            ancestry={}
            merged={k:{} for k in ('standard','fine','features','decisions')}
            records=[]
            for i in range(4):
                q=draw/f'q{i}.fa'
                ids=[]
                for k,s in de.sequences(q):
                    require(hashlib.sha256(s.encode()).hexdigest()==truth[k]['sha256'],'Changed sequence')
                    ids.append(k)
                src=receipts/f'search{i}'
                modes=de.load(src/'modes.json')
                for name in ('base','near','far'):
                    meta=de.load(src/name/'run.json')
                    for role in ('exploratory','stramenopiles','green_plants'):
                        a=modes[name+'_'+role]
                        require(a==modes[name+'_exploratory'] and a['run']==digest(src/name/'run.json') and
                                a['checked']==len(ids)==sum(a['lineages'].values()) and meta['input_sha256']['fasta']==digest(q),'Different mode or queries')
                root=src/(arm+'pair')
                m=de.load(root/'ranks/run.json')
                new=de.load(root/variant/'run.json')
                split=de.load(root/'split/run.json')
                fr.validate_extension(root,m,cert)
                require(new['parent']==digest(root/'ranks/run.json')==split['parent'] and
                        new['split']==digest(root/'split/run.json') and new['extension']==digest(cert) and
                        m['fasta']==new['fasta']==digest(q) and new['channels']==m['channels'] and
                        new['source']==digest(Path(fr.__file__)) and new['ancestors']==digest(root/variant/'ancestors.tsv'),'Invalid rank provenance')
                for row in read(root/variant/'ancestors.tsv'):
                    require(ancestry.setdefault(row['taxid'],row)==row,'Inconsistent ancestors')
                for side,path,expected in [('standard','ranks/assignments.tsv',m['output']),('fine',variant+'/assignments.tsv',new['output']),
                         ('features','split/evidence.tsv',split['output']),('decisions',variant+'/decisions.tsv',new['audit'])]:
                    shard=list(de.table(root/path))
                    require(digest(root/path)==expected and [r['id'] for r in shard]==ids and not merged[side].keys()&set(ids),'Shard mismatch')
                    merged[side].update(zip(ids,shard))
                records.append(dict(old=m,policy=new,modes=modes,evidence=split))
            de.save(d/'shards.json',records)
            export(d/'ancestors.tsv',ancestry)
            for name,entries in merged.items():
                require(truth.keys()==entries.keys(),'Join mismatch')
                export(d/(name+'.tsv'),{k:entries[k] for k in truth})
if __name__=='__main__':collect(*map(Path,sys.argv[1:5]))
