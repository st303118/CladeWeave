"""Apply identical assignment rules to a complete or depleted species panel."""
from data import *
import classify,origin
from score import catalogs,verify

def call(root,blind,panel,dest):
    fasta=blind/'query.fa'
    inputs=(fasta,panel.with_name(panel.name+'_map'),panel/'reference.fa',panel/'species.tsv')
    with staging(dest) as tmp:
        origin.classify(fasta,root/'base',root/'broad',tmp/'profile',*inputs[1:])
        classify.report(tmp/'profile',tmp/'summary',inputs)
        write_tsv(tmp/'panel.tsv','item sha256'.split(),[(x.name,digest(x)) for x in [inputs[2],inputs[3],inputs[1]/'receipt.json']])

def join(root,blind,standard,withdraw,out):
    panel=root/'panel/panel.json'
    detail=json.loads(panel.read_text())
    audit=json.loads((root/'panel.audit.json').read_text())
    require(audit['panel']==digest(panel) and audit['source_taxon_or_exact_overlap']==0,'Reference audit')
    for arm in ['base','broad']:
        run=verify(root/arm)
        require(run['db']['source_sha256']==detail['outputs'][arm+'.faa'] and run['nt_search']['reference']==detail['outputs'][arm+'.fna'],'Panel binding')
        require(sum(1 for _ in catalogs(root/arm,'Rhodophyta'))==4880,'Mode check')
    for p in [standard,withdraw]:
        summary=json.loads((p/'summary/summary.json').read_text())
        require(summary['marker_screen'] and summary['queries']==4880 and not summary['automatic_species_de'],'Species screen')
        require(digest(p/'profile/origin.json')==summary['origin'],'Profile changed')
        for f,h in summary['outputs'].items():require(digest(p/'summary'/f)==h,'Summary changed')
        require(digest(p/'profile/catalog.tsv')==json.loads((p/'profile/origin.json').read_text())['outputs']['catalog.tsv'],'Raw calls changed')
    manifest=json.loads((blind/'public.json').read_text())
    for k,h in manifest['files'].items():require(digest(blind/k)==h,'Query mismatch')
    require(manifest['files']==detail['queries'],'Wrong source')
    rows=list(read(blind/'truth.tsv'))
    calls=[]
    for p,prefix in [(standard,''),(withdraw,'withdraw_')]:
        cat=list(read(p/'profile/catalog.tsv'))
        exports=list(read(p/'summary/transcripts.tsv'))
        require(len(rows)==len(cat)==len(exports)==4880,'Rows')
        for r,c,e in zip(rows,cat,exports):
            require(r['id']==c['transcript_id']==e['transcript_id'] and int(e['length_nt'])==int(r['length_nt']),'Join')
            legacy=c['species_taxid'] if c['channel']=='primary' else ''
            call=e['species_candidate_taxid']
            require(not call or (call==legacy and c['expanded']!='unresolved'),'Novel assignment')
            for k in ('expanded','channel','recovery_only','primary'):
                require(r.get(k,c[k])==c[k],'Lineage change')
                r[k]=c[k]
            require(not c['recovery_only'] or (not legacy and not call and c['expanded']=='unresolved'),'Recovery leak')
            for k,v in [('legacy',legacy),('screened',call),('status',e['species_status']),('genus_candidate',e['candidate_genus']),
                        ('markers',e['exclusive_markers']),('identity',c['identity']),('coverage',c['coverage'])]:r[prefix+k]=v
    with staging(out) as d:
        write_tsv(d/'predictions.tsv',list(rows[0]),(list(r.values()) for r in rows))
        keys='legacy screened withdraw_legacy withdraw_screened'.split()
        labels=[[r['id'],r['species'] if r['role']=='represented' else '']+[r[k] for k in keys] for r in rows if r['region']!='chimera']
        require(len(labels)==4800 and not any('267566' in r[-2:] for r in labels),'Withdrawal')
        write_tsv(d/'labels.tsv',['id','known']+keys,labels)

if __name__=='__main__':
    (join if sys.argv[1]=='join' else call)(*map(Path,sys.argv[2:]))
