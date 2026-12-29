"""From paired FASTQs to lineage profiles and within-lineage expression tests."""
import argparse
from collections import Counter
import math
import os
from pathlib import Path
import sys

import lineage_de as de
import raw_assembly as ra
import raw_quant as rq
import report_de
from envrna import write_tsv
from search import require, digest


def plan(mode, rank, target, taxid, taxonomy):
    require(mode in ('both', 'focal', 'exploratory') and rank in de.RANKS, 'Unknown mode or rank')
    if mode == 'exploratory':
        require(target is None and taxid is None, 'Exploratory mode cannot have a target')
    else:
        require(target and type(taxid) is int and taxid > 1, 'Specify the broad target and rank taxid')
        tree = de.Tree(taxonomy)
        require(tree.ancestor(taxid, rank) == taxid and tree.label(taxid) == target,
                'Target, taxid and rank do not describe the same lineage')
    return ('focal','exploratory') if mode == 'both' else (mode,)


def check_profile(c, a, mode, target):
    meta = ra.load(c/'profile/origin.json')
    summary = ra.load(c/'summary/summary.json')
    for m in (meta, summary):
        require((m['mode'],m['target'],m['queries']) == (mode,target,a['final']['records']),
                'Different classification request or reference size')
    require(meta['inputs']['fasta'] == a['final']['sha256'] and
            summary['origin'] == digest(c/'profile/origin.json') and
            all(digest(c/'summary'/k) == v for k,v in summary['outputs'].items()), 'Changed classification')
    return summary


def compare_tests(focal, exploratory, taxid):
    """The same group should have the same fits. The BH families can differ."""
    def load_rows(path):
        result = {}
        for row in de.table(path/'de.tsv'):
            if row['taxid'] != str(taxid):
                continue
            key = tuple(row[k] for k in ('id','baseline','contrast','method'))
            require(key not in result, 'Duplicate test')
            result[key] = [row[k] for k in ('log2FoldChange','p','within_group_bh')]
        return result
    x,y = load_rows(focal),load_rows(exploratory)
    require(x.keys() == y.keys(), 'Different target membership across modes')
    for k in x:
        for a,b in zip(x[k],y[k]):
            require(a == b or ('NA' not in (a,b) and math.isclose(float(a),float(b),rel_tol=1e-8,abs_tol=1e-14)),
                    'The focal fit changed in exploratory mode')
    return len(x)


def representation(assembly, assignments, matrices, rank, out):
    """Allocate estimated fragments across mutually exclusive evidence channels."""
    info = {}
    for r in de.table(assignments/'assignments.tsv'):
        k = r['id']
        require(k not in info and (not r[rank] or r['channel'] == 'primary'), 'Invalid primary assignment')
        info[k] = (r['channel'],r['lineage'],r[rank])
    sizes = Counter(info.values())
    names = [s['sample'] for s in de.table(assembly/'samples.tsv')]
    counts = {s: Counter() for s in names}
    for r in de.table(matrices/'NumReads.tsv'):
        key = info.pop(r['id'])
        for s in names:
            counts[s][key] += float(r[s])
    require(not info, 'Unquantified feature')
    write_tsv(out/'representation.tsv', 'sample channel lineage taxid transcripts estimated_fragments'.split(),
              ([s,*k,sizes[k],round(counts[s][k],4)] for s in names for k in sorted(sizes)))


def analyze(assembly, quant, classification, taxonomy, out, mode, rank='class', target=None, taxid=None, workers=1):
    require(1 <= workers <= int(os.getenv('SLURM_CPUS_PER_TASK',workers)), 'Invalid worker count')
    modes = plan(mode, rank, target, taxid, taxonomy)
    samples = assembly/'samples.tsv'
    a = rq.checked(assembly)
    ra.design(ra.read_samples(samples))
    q = rq.validate(assembly, quant)
    summary = check_profile(classification,a,mode,target)
    inputs = [assembly/'assembly.json',quant/'quantification.json',classification/'summary/summary.json']
    paths = [Path(__file__),ra.ROOT/'report_de.py',ra.ROOT/'lineage_de.py',de.MODEL]
    hashes = {p.name:digest(p) for p in inputs+paths}
    out.mkdir(parents=True)
    assignments = out/'ranks'
    de.assign(classification, taxonomy, assignments)
    m = ra.load(assignments/'run.json')
    require(m['channels'] == summary['channels'], 'Channel totals changed')
    matrices = quant/'matrices'
    representation(assembly, assignments, matrices, rank, out)
    receipt = dict(version=ra.VERSION, mode=mode, rank=rank, target=target, taxid=taxid, inputs=hashes,
                   channels=m['channels'], rank_counts=m['ranks'][rank], analyses={})
    def verify_samples():
        require(digest(samples) == a['outputs']['samples.tsv'] and
                [r['sample'] for r in de.table(samples)] == [r['sample'] for r in q['samples']],
                'Sample labels or order changed')
    fit_modes(modes, m, assignments, samples, matrices, out, rank, taxid, workers, receipt, verify_samples)
    require(hashes == {p.name:digest(p) for p in inputs+paths} and q == rq.validate(assembly,quant)
            and summary == check_profile(classification,a,mode,target), 'Inputs changed during analysis')
    receipt['outputs'] = {str(p.relative_to(out)):digest(p) for p in out.rglob('*') if p.is_file()}
    ra.save(out/'analysis.json',receipt)
    return receipt


def fit_modes(modes, m, assignments, samples, matrices, out, rank, taxid, workers, receipt, verify_samples):
    for method in modes:
        verify_samples()
        focal = method == 'focal'
        if focal and not m['ranks'][rank].get(str(taxid),0):
            receipt['analyses'][method] = dict(status='no_target_assignments')
            continue
        fit = out/method
        report = out/(method+'_report')
        de.fit(assignments,rank,method,samples,matrices/'NumReads.tsv',matrices/'EffectiveLength.tsv',
               fit,taxid if focal else None,workers)
        report_de.summarize(fit,report,primary='QL')
        groups = list(de.table(fit/'fit/groups.tsv'))
        n = sum(int(g['fitted']) for g in groups)
        receipt['analyses'][method] = dict(status='tested' if n else 'no_estimable_groups', fitted=n,
                                            groups=groups, summary=list(de.table(report/'summary.tsv')))
    if len(modes) == 2 and (out/'focal').is_dir():
        receipt['matching_target_tests'] = compare_tests(out/'focal',out/'exploratory',taxid)
    verify_samples()


def run(args):
    p = vars(args)
    action = p.pop('action')
    dest = p.pop('out')
    require(not dest.is_symlink(), 'Use a fresh output directory')
    out = dest.resolve()
    require(not out.exists() and not out.is_symlink(), 'Use a fresh output directory')
    if action == 'assemble':
        return ra.assemble(out=out,require_de=False,**p)
    if action == 'quantify':
        return rq.quantify(out=out,**p)
    if action == 'analyze':
        return analyze(out=out,**p)
    settings = {k:p.pop(k) for k in ('mode','rank','target','taxid','taxonomy')}
    panels = p.pop('panels').resolve(strict=True)
    settings['taxonomy'] = settings['taxonomy'].resolve(strict=True)
    plan(**settings)
    for arm in ('base','broad'):
        for ext in ('.faa','.fna'):
            require((panels/(arm+ext)).is_file(), 'Missing panel file '+arm+ext)
    ra.versions(['diamond','minimap2','Rscript'])
    assembly, quant, classification = (out/k for k in ('assembly','quant','classification'))
    reference = ra.assemble(out=assembly,**p)
    rq.quantify(assembly,quant,p['threads'],p['workers'])
    cmd = [sys.executable,'-B',ra.ROOT/'classify.py','--fasta',assembly/rq.reference_name(reference),
           '--mode',settings['mode'],'--out',classification,'--taxonomy',settings['taxonomy'],
           '--panels',panels,'--threads',p['threads']]
    if settings['target']:
        cmd.extend(['--target',settings['target']])
    ra.run(cmd,out,'classification.log')
    return analyze(assembly,quant,classification,out=out/'analysis',workers=p['workers'],**settings)


def parser():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--version',action='version',version=ra.VERSION)
    subs = ap.add_subparsers(dest='action',required=True)
    for action in ('run','assemble','quantify','analyze'):
        p = subs.add_parser(action)
        p.add_argument('--out',type=Path,required=True)
        p.add_argument('--workers',type=int,default=1,help='Concurrent libraries or lineage fits')
        if action != 'analyze':
            p.add_argument('--threads',type=int,default=4,help='Total CPU budget')
        if action in ('run','assemble'):
            p.add_argument('--sheet',type=Path,required=True)
            p.add_argument('--strand',choices=list(ra.TYPES),required=True)
            p.add_argument('--memory',type=int,required=True,help='Trinity memory suggestion in GiB')
            p.add_argument('--orientation',dest='proof',type=Path)
            p.add_argument('--dispatcher',type=Path,help='Optional path to a verified ParaFly executable')
            for k,v in [('kmer-min',1),('min-length',40),('clip-r1',0),('clip-r2',0)]:
                p.add_argument('--'+k,type=int,default=v)
            p.add_argument('--no-normalize',dest='normalize',action='store_false')
        else:
            p.add_argument('--assembly',type=Path,required=True)
        if action in ('run','analyze'):
            p.add_argument('--taxonomy',type=Path,required=True)
            p.add_argument('--mode',choices=('focal','exploratory','both'),required=True)
            p.add_argument('--target')
            p.add_argument('--rank',choices=list(de.RANKS),default='class')
            p.add_argument('--taxid',type=int)
        if action == 'run':
            p.add_argument('--provided',type=Path,help='Supply a transcript FASTA to skip Trinity')
            p.add_argument('--panels',type=Path,required=True)
        if action == 'analyze':
            p.add_argument('--quant',type=Path,required=True)
            p.add_argument('--classification',type=Path,required=True)
    return ap


if __name__ == '__main__':
    run(parser().parse_args())
