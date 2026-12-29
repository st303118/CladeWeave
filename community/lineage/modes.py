"""Rebuild each profile separately, including a different focal group, on saved evidence."""
from draw import *
from metrics import verified, read_gz, role
import tempfile
import envrna

def check(blind,root):
    summaries={}
    with tempfile.TemporaryDirectory() as td:
        for arm in ('base','broad'):
            orig=root/arm
            h,rec=verified(orig)
            saved={r['transcript_id']:r for r in read_gz(orig/'exploratory/catalog.tsv.gz')}
            for t in (None,'green_plants','stramenopiles'):
                mode='focal' if t else 'exploratory'
                dest=Path(td)/arm/(t or mode)
                manifest=envrna.run(blind/'query.fa',dest,mode,orig/'evidence.tsv.gz',t,rec['input_sha256']['fasta'],
                                    orig/'target_matches.tsv' if t=='stramenopiles' else None)
                validate=set()
                for r in read_gz(dest/'catalog.tsv.gz'):
                    k=r['transcript_id']
                    require(k not in validate and r['role']==role(r['lineage'],t)
                            and r==dict(saved[k],role=r['role']),'Different single mode call')
                    validate.add(k)
                require(len(validate)==len(saved)==5760,'Unexpected profile size')
                summaries[arm+'_'+(t or mode)]=dict(checked=len(validate),lineages=manifest['profile']['lineages'],run=h)
    print(json.dumps(summaries,sort_keys=True,indent=2))

if __name__=='__main__':check(*map(Path,sys.argv[1:]))
