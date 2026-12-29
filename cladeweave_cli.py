"""Classify mixed transcriptomes and test expression within lineages."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from cladeweave_version import __version__
from cladeweave_refs import check_references
from cladeweave_report import render
from envrna import sequences, write_tsv
import lineage_de as de
import raw_assembly as ra
import raw_workflow as workflow
from search import digest, require
import strand_check

ROOT = ra.ROOT


def invoke(program, *args):
    subprocess.run([sys.executable, '-B', ROOT/program, *map(str, args)], check=True)


def sheet(source, folder, reads=True, test=True):
    """Resolve relative filenames at the source sheet, even after CSV conversion."""
    columns = ['sample','condition'] + (['unit','R1','R2'] if reads else [])
    temp = folder/'samples.tsv'
    with source.open(newline='', encoding='utf-8-sig') as handle, temp.open('x', newline='') as dest:
        reader = csv.reader(handle, delimiter=',' if source.suffix.lower()=='.csv' else '\t',
                            quoting=csv.QUOTE_NONE)
        writer = csv.writer(dest, delimiter='\t', quoting=csv.QUOTE_NONE, lineterminator='\n')
        require(next(reader, []) == columns, 'Expected columns in order: '+', '.join(columns))
        writer.writerow(columns)
        for row in reader:
            require(len(row)==len(columns) and all(v.strip()==v and v and
                    not set(v).intersection('"\r\n\t') for v in row),
                    f'Check fields on line {reader.line_num}. Use unquoted CSV or TSV.')
            if reads:
                row[3:] = [str((source.parent/p).resolve(strict=True)) for p in row[3:]]
            writer.writerow(row)
    rows = ra.manifest(temp) if reads else ra.read_samples(temp)
    if test:
        ra.design(rows)
    return temp


def run_reads(a, samples, taxonomy):
    args = dict(action='run', out=a.out, sheet=samples, provided=a.fasta, proof=a.orientation,
                panels=a.refs, taxonomy=taxonomy, target=a.target, taxid=a.taxid, mode=a.mode,
                rank=a.rank, workers=a.workers, threads=a.threads, memory=a.memory or 8,
                min_length=a.min_length or 40, clip_r1=a.clip_r1, clip_r2=a.clip_r2,
                kmer_min=a.kmer_min or 1, normalize=not a.no_normalize, strand=a.strand)
    if not a.fasta and 'CLADEWEAVE_ENV' in os.environ:
        args['dispatcher'] = Path(os.environ['CLADEWEAVE_ENV'])/'bin/ParaFly.openmp'
    workflow.run(argparse.Namespace(**args))


def run_fasta(a, samples, taxonomy, modes):
    root = a.out.resolve()
    analysis = root/'analysis'
    profile = root/'classification'
    ranks = analysis/'ranks'
    stats = ra.reference(a.fasta)
    analysis.mkdir(parents=True)
    receipt = dict(version=__version__, mode=a.mode, target=a.target, taxid=a.taxid,
                   rank=a.rank, analyses={}, fasta=stats)
    if samples:
        matrix = analysis/'matrices'
        saved = root/'samples.tsv'
        saved.write_bytes(samples.read_bytes())
        de.matrices(saved, a.quant, matrix)
        sources = ra.load(matrix/'run.json')
        first = ra.read_samples(saved)[0]['sample']
        lengths = {r['Name']:int(r['Length']) for r in de.table(a.quant/first/'quant.sf')}
        require(lengths == {k:len(s) for k,s in sequences(a.fasta)}, 'FASTA and Salmon IDs or lengths differ')
        del lengths

        def verify():
            require(digest(saved) == sources['samples'] and
                    all(digest(a.quant/name/'quant.sf')==h for name,h in sources['quant'].items()) and
                    all(digest(matrix/k)==h for k,h in sources['outputs'].items()), 'Salmon inputs changed')
        verify()
    cmd = [sys.executable,'-B',ROOT/'classify.py','--fasta',a.fasta.resolve(),'--mode',a.mode,
           '--panels',a.refs.resolve(),'--taxonomy',taxonomy.resolve(),'--out',profile,'--threads',a.threads]
    if a.target:
        cmd += ['--target',a.target]
    ra.run(cmd,root,'classification.log')
    summary = workflow.check_profile(profile, {'final':stats}, a.mode, a.target)
    de.assign(profile,taxonomy,ranks)
    meta = ra.load(ranks/'run.json')
    require(meta['channels']==summary['channels'], 'Channel totals changed')
    receipt.update(channels=meta['channels'], rank_counts=meta['ranks'][a.rank])
    if samples:
        workflow.representation(root,ranks,matrix,a.rank,analysis)
        workflow.fit_modes(modes,meta,ranks,saved,matrix,analysis,a.rank,a.taxid,a.workers,receipt,verify)
    require(stats['sha256']==digest(a.fasta), 'Transcriptome changed')
    receipt['outputs'] = {str(p.relative_to(analysis)):digest(p) for p in analysis.rglob('*') if p.is_file()}
    ra.save(analysis/'analysis.json',receipt)


def validate(a):
    require(not a.out.exists() and not a.out.is_symlink(), 'Choose a new output directory')
    require(a.fasta or a.samples, 'Supply --fasta or paired --samples')
    require(not a.quant or (a.fasta and a.samples), '--quant requires --fasta and a two-column --samples sheet')
    reads = bool(a.samples and not a.quant)
    require(reads == bool(a.strand), 'Specify --strand only and always for paired reads')
    require(reads or not (a.orientation or a.min_length is not None or a.clip_r1 or a.clip_r2),
            'Trimming and orientation options require paired reads')
    require(not a.fasta or not (a.memory is not None or a.no_normalize or a.kmer_min is not None),
            'Trinity options apply only when assembling reads')
    require(1 <= a.workers <= a.threads <= int(os.getenv('SLURM_CPUS_PER_TASK',a.threads)),
            'Require 1 <= workers <= threads <= allocated CPUs')
    require(all(n is None or n>0 for n in (a.memory,a.min_length,a.kmer_min))
            and min(a.clip_r1,a.clip_r2)>=0, 'Invalid memory or trimming thresholds')
    require(not a.fasta or a.fasta.suffix.lower() != '.gz', 'Use an uncompressed transcript FASTA')
    return reads


def execute(a):
    reads = validate(a)
    taxonomy = a.taxonomy or a.refs
    modes = workflow.plan(a.mode, a.rank, a.target, a.taxid, taxonomy)
    inputs = {k:digest(v) for k,v in [('samples',a.samples),('fasta',a.fasta),('orientation',a.orientation)] if v}
    with tempfile.TemporaryDirectory() as tmp:
        samples = sheet(a.samples,Path(tmp),reads) if a.samples else None
        print('Checking reference panels', flush=True)
        refs = check_references(a.refs,taxonomy)
        if reads:
            print('Preparing paired libraries', flush=True)
            run_reads(a,samples,taxonomy)
        else:
            run_fasta(a,samples,taxonomy,modes)
    require(all(digest(getattr(a,k))==h for k,h in inputs.items()), 'Input files changed')
    for name,h in refs['output_sha256'].items():
        where = taxonomy if name.endswith('.dmp') else a.refs
        require(digest(where/name)==h, 'Reference changed: '+name)
    html = render(a.out,a.out/'report.html')
    options = {k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()}
    ra.save(a.out/'run.json',dict(version=__version__,options=options,inputs=inputs,
            references=refs['output_sha256'],analysis=digest(a.out/'analysis/analysis.json'),report=digest(html)))
    print('Open',html)


def demo(a):
    require(not a.out.exists() and not a.out.is_symlink(), 'Choose a new demo directory')
    a.out.mkdir(parents=True)
    src, dest = a.out/'inputs', a.out/'results'
    invoke('community/raw/fixture.py',src)
    invoke('cladeweave','run','--samples',src/'samples.tsv','--strand','RF','--refs',src,
           '--mode','both','--target','green_plants','--taxid',9000011,'--memory',2,
           '--threads',a.threads,'--out',dest)
    invoke('community/raw/score_fixture.py',src,dest,a.out/'score')
    print('Checked the artificial mixture. Open',dest/'report.html')


def parser():
    p = argparse.ArgumentParser(prog='cladeweave',description=__doc__)
    p.add_argument('--version',action='version',version='CladeWeave '+__version__)
    sub = p.add_subparsers(dest='action',required=True)
    sub.add_parser('check',help='Verify the activated installation')
    sub.add_parser('refs',help='Build or verify reference panels')
    r = sub.add_parser('report',help='Render an offline HTML report from an existing run')
    r.add_argument('folder',type=Path)
    r.add_argument('--out',type=Path)
    d = sub.add_parser('demo',help='Run both modes on artificial paired libraries')
    s = sub.add_parser('strand',help='Check read orientation with a known sense CDS FASTA')
    s.add_argument('--reference',type=Path,required=True)
    s.add_argument('--samples',type=Path,required=True)
    t = sub.add_parser('run',help='Start from paired reads, a transcript FASTA or saved Salmon estimates')
    for q in (s,t,d):
        q.add_argument('--out',type=Path,required=True,help='New output directory')
        q.add_argument('--threads',type=int,default=2,help='Total CPU budget (default 2)')
    t.add_argument('--refs',type=Path,required=True,help='Directory from refs build or a custom panel pair')
    t.add_argument('--taxonomy',type=Path,help='Separate nodes.dmp and merged.dmp directory')
    t.add_argument('--fasta',type=Path,help='Transcript FASTA. Omit to assemble paired reads')
    t.add_argument('--samples',type=Path,help='CSV or TSV. Omit for classification only')
    t.add_argument('--quant',type=Path,help='Existing SAMPLE/quant.sf directories. Requires --fasta and --samples')
    t.add_argument('--mode',choices=['exploratory','focal','both'],default='exploratory')
    t.add_argument('--target',help='Broad label in lineages.tsv for focal or both')
    t.add_argument('--rank',choices=de.RANKS,default='class')
    t.add_argument('--taxid',type=int,help='NCBI ID at requested rank for focal or both')
    t.add_argument('--workers',type=int,default=1,help='Concurrent samples or model fits (default 1)')
    t.add_argument('--strand',choices=ra.TYPES,help='Required for reads. U means unstranded')
    t.add_argument('--orientation',type=Path,help='Optional orientation.json from strand')
    t.add_argument('--memory',type=int,help='Trinity memory suggestion in GiB (default 8)')
    t.add_argument('--no-normalize',action='store_true',help='Disable Trinity in silico normalization')
    t.add_argument('--kmer-min',type=int,help='Trinity minimum k-mer count (default 1)')
    t.add_argument('--min-length',type=int,help='Minimum trimmed read length (default 40)')
    for mate in ('r1','r2'):
        t.add_argument('--clip-'+mate,type=int,default=0,help='Bases to remove from the 5-prime end')
    return p


def main():
    if sys.argv[1:2]==['refs']:
        return sys.exit(subprocess.call([sys.executable,'-B',ROOT/'cladeweave_refs.py',*sys.argv[2:]]))
    p = parser()
    a = p.parse_args()
    try:
        if a.action=='check':
            invoke('environment/verify.py')
            invoke('check_environment.py','--raw')
        elif a.action=='run':
            execute(a)
        elif a.action=='demo':
            demo(a)
        elif a.action=='report':
            print(render(a.folder,a.out or a.folder/'report.html'))
        elif a.action=='strand':
            require(1 <= a.threads <= int(os.getenv('SLURM_CPUS_PER_TASK',a.threads)), 'Invalid thread budget')
            with tempfile.TemporaryDirectory() as tmp:
                strand_check.run(sheet(a.samples,Path(tmp),test=False),a.reference,a.out,a.threads)
    except (OSError,ValueError,KeyError,IndexError,csv.Error,subprocess.CalledProcessError) as exc:
        p.error(str(exc))
