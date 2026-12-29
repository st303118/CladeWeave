"""Rebuild individual modes, change the focal target and check the saved joint output."""
from panel import *
PLAN={'field_target':'green_plants'}
from metrics import verified, read_gz, role
import tempfile,envrna

def check(query,root):
    summaries={}
    n=sum(1 for _ in de.sequences(query))
    with tempfile.TemporaryDirectory() as td:
        for arm in ('base','far','near'):
            orig=root/arm
            h,rec=verified(orig)
            saved={r['transcript_id']:r for r in read_gz(orig/'exploratory/catalog.tsv.gz')}
            require(len(saved)==n and all(r['role']==role(r['lineage'],None) for r in saved.values()),'Exploratory role')
            for t in (None,'stramenopiles',PLAN['field_target']):
                mode='focal' if t else 'exploratory'
                dest=Path(td)/arm/(t or mode)
                manifest=envrna.run(query,dest,mode,orig/'evidence.tsv.gz',t,rec['input_sha256']['fasta'],
                                    orig/'target_matches.tsv' if t==PLAN['field_target'] else None)
                validate=set()
                for r in read_gz(dest/'catalog.tsv.gz'):
                    k=r['transcript_id']
                    require(k not in validate and r['role']==role(r['lineage'],t)
                            and r==dict(saved[k],role=r['role']),'Different single mode call')
                    validate.add(k)
                require(len(validate)==n,'Unexpected profile size')
                if t==PLAN['field_target']:
                    require(all(r==dict(saved[r['transcript_id']],role=role(r['lineage'],t))
                        for r in read_gz(orig/'focal/catalog.tsv.gz')) and
                        [r['transcript_id'] for r in read_gz(orig/'focal/catalog.tsv.gz')]==list(saved),'Joint focal mismatch')
                summaries[arm+'_'+(t or mode)]=dict(checked=n,lineages=manifest['profile']['lineages'],run=h)
    de.save(root/'modes.json',summaries)
if __name__=='__main__':check(*map(Path,sys.argv[1:]))
