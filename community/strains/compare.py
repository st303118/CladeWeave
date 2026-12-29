"""Verify search binding and generate the predeclared model inputs from blinded calls."""
from data import *
from score import catalogs,verify
from strain_support import merge
import origin

def evaluate(root,blind,first,second,out):
    panel=root/'panel/panel.json'
    detail=json.loads(panel.read_text())
    audit=json.loads((root/'panel.audit.json').read_text())
    require(audit['panel']==digest(panel) and audit['source_taxon_or_exact_overlap']==0,'Reference audit')
    for arm in ['base','broad']:
        run=verify(root/arm)
        require(run['db']['source_sha256']==detail['outputs'][arm+'.faa'] and run['nt_search']['reference']==detail['outputs'][arm+'.fna'],'Panel binding')
        require(sum(1 for _ in catalogs(root/arm,'stramenopiles'))==4880,'Mode check')
    manifest=json.loads((blind/'public.json').read_text())
    for k,h in manifest['files'].items():require(digest(blind/k)==h,'Query mismatch')
    require(manifest['files']==detail['queries'],'Wrong source')
    with staging(out) as d:
        origin.classify(blind/'query.fa',root/'base',root/'broad',d/'profile')
        merge(blind/'query.fa',d/'profile',first,second,d/'joint')
        rows=list(read(blind/'truth.tsv'))
        calls=list(read(d/'joint/strain_candidates.tsv'))
        raw=list(read(d/'profile/catalog.tsv'))
        require(len(rows)==len(calls)==len(raw)==4880,'Size')
        keys='first second union screened'.split()
        for r,y,c in zip(rows,calls,raw):
            require(r['id']==y['id']==c['transcript_id'] and r['length_nt']==c['length_nt'],'Sequence identity')
            require(not any(y[k] for k in keys) or (c['channel']=='primary' and c['expanded']!='unresolved' and not c['recovery_only']),'Leakage')
            r['chimera_partner']=r.pop('second')
            r.update(y)
            r['primary']=c['primary']
        write_tsv(d/'predictions.tsv',list(rows[0]),(list(r.values()) for r in rows))
        labels=[[r['id'],r['species'] if r['role']=='represented' else '']+[r[k] for k in keys] for r in rows if r['region']!='chimera']
        require(len(labels)==len({r[0] for r in labels})==4800,'DE count')
        write_tsv(d/'labels.tsv',['id','known']+keys,labels)

if __name__=='__main__':evaluate(*map(Path,sys.argv[1:]))
