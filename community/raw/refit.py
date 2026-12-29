"""Repeat the two class-level expression fits from saved count and effective-length matrices."""
from pathlib import Path
import argparse
import math
from verify import E,STUDIES,study_result,ra,de,require
from report_de import summarize


def refit(study,out,workers):
    study_result(study)
    p=E/study
    m=ra.load(p/'evidence.json')
    out.mkdir(parents=True)
    for mode,stats in m['analyses'].items():
        if stats['status']=='no_target_assignments':
            print('No target assignments for',study)
            continue
        dest=out/mode
        de.fit(p/'ranks','class',mode,p/'samples.tsv',p/'NumReads.tsv',p/'EffectiveLength.tsv',
               dest,m['taxid'] if mode=='focal' else None,workers)
        summarize(dest,out/(mode+'_report'))
        def keyed(path):
            return {(r['id'],r['method'],r['contrast']):r for r in de.table(path)}
        old=keyed(p/(mode+'.tsv'))
        new=keyed(dest/'de.tsv')
        require(old.keys()==new.keys(),'Model membership differs')
        for key,r in old.items():
            s=new[key]
            for k in r:
                if r[k]==s[k]:continue
                require(k in ('log2FoldChange','within_group_bh','report_bh','p') and 'NA' not in (r[k],s[k])
                        and math.isclose(float(r[k]),float(s[k]),rel_tol=1e-6,abs_tol=1e-12),
                        'Model results differ at '+str((key,k)))
        print(study,mode,len(new),'rows reproduced')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--study',choices=list(STUDIES),required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--workers',type=int,default=1)
    refit(**vars(p.parse_args()))
