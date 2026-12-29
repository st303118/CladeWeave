"""Cross-check both profiles and export compact, portable evidence from the paired-read trials."""
from pathlib import Path
import tempfile
import sys
import shutil
import json
import csv

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT))
import envrna
import lineage_de as de
import raw_assembly as ra
import raw_quant as rq
import raw_workflow as wf
from search import digest, require

STUDIES = {'plant': ('green_plants',3398), 'diatom': ('stramenopiles',33849)}


def modes(query,c,target,n):
    results = {}
    panel = ra.load(HERE.parent/'fine/evidence/deployment/panel.json')['outputs']
    with tempfile.TemporaryDirectory() as temp:
        for arm in ('base','broad'):
            src = c/arm
            h,m = de.transfer.verified(src)
            require(m['mode']=='both' and m['target']==target and
                    m['db']['source_sha256']==panel[arm+'.faa'] and
                    m['input_sha256']['nucleotide']==panel[arm+'.fna'],'Wrong search panel')
            saved = {r['transcript_id']:r for r in de.table(src/'exploratory/catalog.tsv.gz')}
            require(len(saved)==n,'Incomplete catalog')
            for t in (None,target):
                mode = 'focal' if t else 'exploratory'
                dest = Path(temp)/arm/mode
                result = envrna.run(query,dest,mode,src/'evidence.tsv.gz',t,m['input_sha256']['fasta'],
                                    src/'target_matches.tsv' if t else None)
                rows = list(de.table(dest/'catalog.tsv.gz'))
                require([r['transcript_id'] for r in rows]==list(saved) and
                        all(r==dict(saved[r['transcript_id']],role=envrna.role(r['lineage'],t)) for r in rows)
                        and rows==list(de.table(src/mode/'catalog.tsv.gz')), 'Individual and joint runs differ')
                results[arm+'_'+mode] = dict(checked=n, lineages=result['profile']['lineages'], search=h)
    return results


def export(study,a,q,c,d,out):
    target,taxid = STUDIES[study]
    asm = rq.checked(a)
    quant = rq.validate(a,q)
    profile = wf.check_profile(c,asm,'both',target)
    record = ra.load(d/'analysis.json')
    require(record['mode']=='both' and record['taxid']==taxid and record['rank']=='class'
            and all(digest(d/k)==v for k,v in record['outputs'].items()), 'Wrong or incomplete analysis')
    require(record['inputs']['assembly.json']==digest(a/'assembly.json') and
            record['inputs']['quantification.json']==digest(q/'quantification.json') and
            record['inputs']['summary.json']==digest(c/'summary/summary.json'), 'Wrong parents')
    n = asm['final']['records']
    out.mkdir()
    verify = modes(a/rq.FINAL,c,target,n)
    names = {k:'q%06d'%i for i,(k,s) in enumerate(envrna.sequences(a/rq.FINAL),1)}
    require(len(names)==n,'Invalid sequences')
    def recode(src,dest):
        with src.open(newline='') as f:
            rd = csv.reader(f,delimiter='\t')
            header = next(rd)
            require(header[0]=='id','Unexpected columns')
            envrna.write_tsv(dest,header,([names[r[0]],*r[1:]] for r in rd))
    with (out/'format.tsv').open('x',newline='') as f:
        writer = csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(['sample','expected','compatible_ratio','orientation_basis'])
        for r in quant['samples']:
            m = ra.load(q/r['sample']/'lib_format_counts.json')
            writer.writerow([r['sample'],m['expected_format'],m.get('compatible_fragment_ratio','NA'),asm['inputs']['orientation']['basis']])
    for path in (a/'qc.tsv',a/'samples.tsv',q/'quant.tsv',d/'representation.tsv'):
        shutil.copyfile(path,out/path.name)
    for k in ('NumReads.tsv','EffectiveLength.tsv'):
        recode(q/'matrices'/k,out/k)
    rank = out/'ranks'
    rank.mkdir()
    recode(d/'ranks/assignments.tsv',rank/'assignments.tsv')
    meta = ra.load(d/'ranks/run.json')
    meta['output'] = digest(rank/'assignments.tsv')
    ra.save(rank/'run.json',meta)
    for mode,info in record['analyses'].items():
        if info['status']=='no_target_assignments':continue
        f = d/mode
        recode(f/'de.tsv',out/(mode+'.tsv'))
        shutil.copyfile(f/'fit/groups.tsv',out/(mode+'_groups.tsv'))
        shutil.copyfile(d/(mode+'_report')/'summary.tsv',out/(mode+'_summary.tsv'))
    proof = dict(study=study, version=ra.VERSION, taxid=taxid,target=target, modes=verify,
                 final=asm['final'], unfiltered=asm['unfiltered'], orientation=asm['inputs']['orientation'],
                 raw=asm['inputs']['raw'], parameters=asm['parameters'], fastp=sorted({r['fastp_version'] for r in asm['summary']}),
                 channels=profile['channels'], primary=profile['primary'], analyses=record['analyses'],
                 matched_tests=record.get('matching_target_tests',0), inputs=record['inputs'],
                 source=digest(Path(__file__)), samples=quant['samples'],
                 files={str(p.relative_to(out)):digest(p) for p in out.rglob('*') if p.is_file()})
    ra.save(out/'evidence.json',proof)


if __name__=='__main__':
    if len(sys.argv)!=7:
        raise SystemExit('Usage: audit.py study assembly quant classification analysis fresh_output')
    export(sys.argv[1],*map(Path,sys.argv[2:]))
