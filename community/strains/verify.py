"""Recompute strain calls, eligibility, observed errors, DE metrics and BH from audit tables."""
import tempfile
from score_strains import *
import calibrate_strains as gate
from strain_support import joint,compatible

def check(folder):
    policy=json.loads((folder/'frozen.json').read_text())
    for f,h in json.loads((folder/'checksums.json').read_text()).items():
        require(digest(folder/f)==h,'Changed '+f)
    old=set()
    for name in ['development','validation']:
        a=folder/name
        ident,species,q=gate.read_run(a/'first',a/'second',a/'joint')
        require(ident==policy['binding'] and (q==policy['calibration_query'])==(name=='development'),'Binding')
        docs=[json.loads((a/arm/'evidence.json').read_text()) for arm in ['first','second']]
        dual=compatible(*docs)
        modes=json.loads((a/'modes.json').read_text())
        for arm in ['base','broad']:
            tests=[modes[arm+'_'+m] for m in ('stramenopiles','green_plants','exploratory')]
            require(tests[0]==tests[1]==tests[2] and tests[0]['checked']==4880,'Modes')
        audit=json.loads((a/'panel.audit.json').read_text())
        require(audit['panel']==digest(a/'panel.json') and audit['source_taxon_or_exact_overlap']==0,'Reference audit')
        require(set(audit['excluded'])=={int(r['species']) for r in read(catalog(name=='validation')) if r['role'] in ['represented','absent']},'Exclusion')
        rows=list(read(a/'predictions.tsv'))
        truth={r['id']:r for r in rows}
        require(len(rows)==len(truth)==4880,'Missing validation rows')
        for r,y in itertools.zip_longest(rows,read(a/'joint/strain_candidates.tsv')):
            require(r and y and all(r[k]==v for k,v in y.items()),'Candidate export')
            if r['recovery_only'] or r['channel']!='primary':
                require(not any(r[k] for k in masks(rows)[1:]),'Recovery or secondary assignment in species output')
        if name=='validation':
            gained=Counter(r['status'] for r in rows if r['checked_multi'] and not r['checked_first'])
            lost=Counter(r['status'] for r in rows if r['checked_first'] and not r['checked_multi'])
            require(gained=={'stringent_match':51,'cross_strain':11} and
                    lost=={'close_or_saturated':14,'opposing_marker':6,'opposing_species':1},'Paired changes')
            require(all(r['second']==r['checked_multi'] for r in rows if r['checked_multi']
                        and not r['checked_first'] and r['status']=='stringent_match'),'Alternate call')
            for r in read(a/'calibration.tsv'):
                c=policy['counts'][r['rule']][r['species']]
                require(all(int(r[k])==int(v) for k,v in c.items()),'Eligibility table')
        keys=set()
        for r in rows:
            keys.update([r['locus'],r['protein']])
            if r['chimera_partner']:keys.update(r['chimera_partner'].split('|')[6:8])
        require(not keys.intersection(old),'Reused accession or locus')
        old.update(keys)
        if name=='development':
            for k in policy['excluded_training_ids']:del truth[k]
            recalculated=gate.assess(species,truth,[r for r in rows if r['id'] in truth])
            require(recalculated==policy['counts'],'Eligibility')
        else:
            with tempfile.TemporaryDirectory() as td:
                dest=Path(td)/'run'
                gate.apply(a/'first',a/'second',a/'joint',folder/'frozen.json',dest)
                for p in dest.iterdir():require(digest(p)==digest(a/p.name),'Decision replay')
        for r,x,y in itertools.zip_longest(rows,read(a/'first/markers.tsv'),read(a/'second/markers.tsv')):
            require(r and x and y and x['id']==y['id']==r['id'],'Alignment order')
            t=joint(x,y,r['expanded'] if r['channel']=='primary' else '',dual,species)
            require(list(map(str,t))==[r[k] for k in 'first second union screened status shared_dna shared_peptide'.split()],'Assignment replay')
            if name=='validation':require(gate.filter_calls(r,policy)==[r['checked_first'],r['checked_multi']],'Eligibility replay')
        with tempfile.TemporaryDirectory() as td:
            d=Path(td)/'scores'
            run(a,a,a,d)
            for f in d.iterdir():require(digest(f)==digest(a/'scores'/f.name),f.name)
        print(name,len(rows),'assignments verified, including separate recovery. All fits and BH adjustments recounted.')
    import report
    require(report.build()==(folder/'report.html').read_text(),'Offline report differs')
if __name__=='__main__':check(HERE8)
