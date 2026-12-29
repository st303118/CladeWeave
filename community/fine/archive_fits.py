"""Keep one copy of each distinct fitted table and check both reporting modes."""
from panel import *
import fit, fit_diagnostic,model_review as mr
import shutil

def compact(out,study,root,dest):
    protocol=de.load(HERE/'protocol.json')
    target=protocol['groups'][study]
    info=de.load(out/'manifest.json')
    for k,h in info['code'].items():
        require(digest((S if (S/k).exists() else HERE)/k)==h,'Model code changed')
    for k,h in info['files'].items():require(digest(out/k)==h,'Changed results')
    require(info['study']==study and len(info['jobs'])==25,'Unexpected study')
    for p in ['counts.tsv','samples.tsv']:
        require(digest(root/study/p)==digest(out/'cohort'/p),'Count input changed')
    truth=[r['id'] for r in read(root/study/'counts.tsv')]
    with staging(dest) as d:
        shutil.copyfile(out/'manifest.json',d/'manifest.json')
        import re
        session=(out/'source_family_focal/fit/session.txt').read_text()
        (d/'session.tsv').write_text(re.sub(r'(?m)^BLAS/LAPACK: .*/([^/\n]+)$',r'BLAS/LAPACK: \1',session))
        def copy(k):
            path=out/k
            g=d/k
            g.mkdir()
            for f in ('de.tsv','summary.tsv'):shutil.copyfile(path/f,g/f)
            shutil.copyfile(path/'fit/groups.tsv',g/'groups.tsv')
        for key,rank,mode in info['jobs']:
            run='_'.join([key,rank,mode])
            path=out/run
            t=target[rank]
            if key=='source':
                require([(r['id'],r['channel'],r['group']) for r in read(path/'labels.tsv')]==[(k,'primary',t) for k in truth],'Source comparator mismatch')
                copy(run)
                continue
            arm,policy=key.split('_')
            data=out/'cohort'/key
            selected=set(truth)
            require(list(read(data/'assignments.tsv'))==[r for r in read(root/arm/(policy+'.tsv')) if r['id'] in selected],'Study assignments differ')
            if (path/'skipped.json').is_file():
                require(mode=='focal' and not any(r[rank]==t for r in read(data/'assignments.tsv')),'Missing fit')
                continue
            require(list(de.labels(data,rank,mode,t if mode=='focal' else None))==
                    [tuple(r.values()) for r in read(path/'labels.tsv')],'Nonprimary or altered membership')
            if mode=='exploratory':
                copy(run)
                continue
            other=out/'_'.join([key,rank,'exploratory'])
            require(list(read(path/'fit/groups.tsv'))==[r for r in read(other/'fit/groups.tsv') if r['group']==t],'Group mismatch')
            require(list(read(path/'fit/tests.tsv'))==[r for r in read(other/'fit/tests.tsv') if r['group']==t],'Different fits by mode')
            require(all(mr.close(r['report_bh'],r['within_group_bh']) for r in read(path/'de.tsv')),'Focal BH mismatch')
        (d/'diagnostics').mkdir()
        for key,rank,t in info['audits']:
            p=out/'diagnostics'/('_'.join([key,rank,t])+'.tsv')
            mr.check_and_summarize(out/(key+'_family_focal')/'de.tsv',p,t,root/study/'counts.tsv')
            shutil.copyfile(p,d/'diagnostics'/p.name)
if __name__=='__main__':compact(Path(sys.argv[1]),sys.argv[2],Path(sys.argv[3]),Path(sys.argv[4]))
