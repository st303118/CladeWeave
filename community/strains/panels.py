"""Create two independently searched CDS panels, one record per species per panel."""
from data import *
from contextlib import ExitStack

def build(root,out):
    src=list(read(HERE8/'sources.tsv'))
    anchors=[x for x in src if x['role']=='anchor']
    # IMET1 has organelle CDS only. Keep the single nuclear panel for this species.
    extra={x['species']:x for x in src if x['role']=='strain' and x['assembly']!='GCA_051622145.2'}
    require(len(anchors)==11 and len(extra)==6 and len({e['sample'] for e in src})==len(src),'Source overlap')
    require(all(e['species'] in {a['species'] for a in anchors} for e in extra.values()),'Unmatched strain')
    with staging(out) as stage, ExitStack() as ctx:
        writers={}
        for arm in ['first','second']:
            dest=stage/arm
            dest.mkdir()
            writers[arm]=ctx.enter_context((dest/'reference.fa').open('w'))
            records=[extra.get(e['species'],e) if arm=='second' else e for e in anchors]
            fields='taxid genus lineage biosample assembly strain'.split()
            write_tsv(dest/'species.tsv',fields,([e[k] for k in 'species genus lineage sample assembly strain'.split()] for e in records))
        for e in anchors+list(extra.values()):
            arms=['second'] if e['role']=='strain' else ['first'] if e['species'] in extra else ['first','second']
            n=0
            for n,(_,_,_,s,_) in enumerate(coding(root,e),1):
                for arm in arms:writers[arm].write('>{}_{} taxid={}\n{}\n'.format(e['assembly'],n,e['species'],s))
            require(n>=500,e['assembly'])
            print(e['assembly'],n,flush=True)

if __name__=='__main__':build(*map(Path,sys.argv[1:]))
