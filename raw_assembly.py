"""Validate paired libraries, trim each one, and build a shared de novo reference."""
import concurrent.futures as cf
import csv,os,sys,json,shutil,subprocess,shlex,re,hashlib,tempfile
from pathlib import Path
from collections import Counter
from search import require,digest
from envrna import sequences,write_tsv
import read_qc,strand_check
VERSION='0.12.0-dev'
ROOT=Path(__file__).resolve().parent
TYPES={'U':'IU','FR':'ISF','RF':'ISR'}
ID=re.compile(r'[a-zA-Z0-9][a-zA-Z0-9_.-]*')

def save(path,obj):
    """Publish a receipt only after its contents are durable, without overwriting."""
    with tempfile.NamedTemporaryFile(mode='w',dir=path.parent,delete=False) as f:
        json.dump(obj,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')
        f.flush()
        os.fsync(f.fileno())
    os.link(f.name,path)
    Path(f.name).unlink()

def load(path):return json.loads(path.read_text())
def manifest(sheet):
    with sheet.open(newline='',encoding='utf-8-sig') as f:
        rd=csv.DictReader(f,delimiter='\t')
        require(rd.fieldnames==['sample','condition','unit','R1','R2'],'Expected sample, condition, unit, R1 and R2 in order')
        rows=list(rd)
    require(rows and all(None not in r and all(r.values()) for r in rows),'Empty or malformed sample sheet')
    names=set()
    reserved={'index','index.log','matrices','quant.tsv','quantification.json','format.tsv','logs'}
    units=set()
    files=set()
    for r in rows:
        name=r['sample']
        require(all(ID.fullmatch(r[k]) for k in ['sample','condition','unit']) and name!='id','Use simple sample, condition and unit labels')
        require(name.casefold() not in names and r['unit'].casefold() not in units,'Repeated sample or biological unit. Combine technical lanes first.')
        label=name.casefold()
        require(label not in reserved and label+'.log' not in reserved, 'Sample name conflicts with an output path')
        reserved.update([label,label+'.log'])
        names.add(label)
        units.add(r['unit'].casefold())
        for side in ['R1','R2']:
            p=(sheet.parent/r[side]).resolve(strict=True)
            require(p.is_file() and p.stat().st_size,'Empty or invalid FASTQ')
            key=p.stat().st_dev,p.stat().st_ino
            require(key not in files,'Reused input file')
            files.add(key)
            r[side]=p
    return rows

def design(rows):
    sizes=Counter(r['condition'] for r in rows)
    require(len(sizes)>=2 and min(sizes.values())>=3,'DE requires at least two groups of three independent units')
    return sizes

def hashes(rows):
    return {r['sample']:{k:digest(r[k]) for k in ['R1','R2']} for r in rows}

def direction(rows,raw,strand,proof):
    require(strand in TYPES,'Provide U, FR or RF')
    if proof is None:return {'strand':strand,'basis':'declared'}
    result=load(proof)
    groups=result['data']
    require([x['sample'] for x in groups]==[r['sample'] for r in rows] and
            re.fullmatch('[a-f0-9]{64}',result['reference']),'Different orientation panel or samples')
    for x in groups:
        k=x['sample']
        require(x['r1_sha256']==raw[k]['R1'] and x['r2_sha256']==raw[k]['R2'],'Evidence for other reads')
        require(all(type(x[n])==int and x[n]>=0 for n in ('FR','RF','sampled')) and
                x['sampled']>=x['FR']+x['RF'] and strand_check.verdict(x['FR'],x['RF'])==strand==x['direction'],
                'Insufficient or conflicting strand evidence for '+k)
    return dict(strand=strand,basis='CDS',proof=digest(proof),reference=result['reference'])

def executable(name):
    p=shutil.which(str(name))
    require(p is not None,'Missing program '+str(name))
    return str(Path(p).absolute())

def versions(names):
    return {k:dict(path=executable(k),sha256=digest(Path(executable(k)))) for k in names}

def run(args,folder,log,env=None):
    args=list(map(str,args))
    with (folder/log).open('xb') as f:
        f.write((shlex.join(args)+'\n').encode())
        f.flush()
        subprocess.run(args,cwd=folder,stdin=subprocess.DEVNULL,stdout=f,stderr=subprocess.STDOUT,env=env,check=True)

def reference(fasta):
    sizes={}
    for k,s in sequences(fasta):
        require(k not in sizes and len(s)>0,'Duplicate or empty reference feature')
        sizes[k]=len(s)
    require(sizes,'Empty assembled reference')
    return dict(records=len(sizes),bases=sum(sizes.values()),shortest=min(sizes.values()),longest=max(sizes.values()),sha256=digest(fasta))

def validate_assembly(folder):
    result=load(folder/'assembly.json')
    require(result['version']==VERSION and result['sources']==sources(),'Incompatible assembly driver')
    require(all(digest(folder/k)==v for k,v in result['outputs'].items()),'Changed assembly or cleaned reads')
    return result

def sources():
    return {k:digest(ROOT/k) for k in ['read_qc.py','raw_assembly.py','strand_check.py','envrna.py','search.py']}

def assemble(sheet,out,strand,threads,memory,workers=1,proof=None,min_length=40,clip_r1=0,clip_r2=0,
             kmer_min=1,normalize=True,dispatcher=None,require_de=True):
    sheet=sheet.resolve(strict=True)
    require(not out.is_symlink(),'Use a fresh output directory')
    out=out.resolve()
    require(not out.exists() and re.fullmatch(r'[A-Za-z0-9_./-]+',str(out)),'Use a fresh destination with a shell-safe absolute path')
    require(all(isinstance(n,int) and n>0 for n in [threads,memory,workers,min_length,kmer_min]) and workers<=threads,'Invalid resources or thresholds')
    require(threads<=int(os.environ.get('SLURM_CPUS_PER_TASK',threads)),'Threads exceed allocation')
    sheet_hash=digest(sheet)
    rows=manifest(sheet)
    require(digest(sheet)==sheet_hash,'Sample sheet changed during parsing')
    if require_de:design(rows)
    params=dict(threads=threads,memory_gib=memory,workers=workers,min_length=min_length,clip_r1=clip_r1,
                clip_r2=clip_r2,kmer_min=kmer_min,normalize=normalize,paired_only=True)
    tools=versions(['fastp','Trinity','salmon']+([str(dispatcher)] if dispatcher else []))
    raw=hashes(rows)
    require(len({h for mates in raw.values() for h in mates.values()})==2*len(rows),'Repeated file contents, check mates and sample independence')
    proof_hash=digest(proof) if proof else None
    orientation=direction(rows,raw,strand,proof)
    require(proof_hash==orientation.get('proof'),'Orientation proof changed')
    require(digest(sheet)==sheet_hash,'Sample sheet changed during preflight')
    inputs=dict(sheet=sheet_hash,raw=raw,orientation=orientation)
    src=sources()
    out.mkdir(parents=True)
    save(out/'start.json',dict(inputs=inputs,parameters=params,tools=tools,sources=src))
    write_tsv(out/'samples.tsv',['sample','condition'],([r['sample'],r['condition']] for r in rows))
    def clean(r):
        d=out/'qc'/r['sample']
        d.mkdir(parents=True)
        return read_qc.process(r['sample'],r['R1'],r['R2'],d,threads//workers,min_length,clip_r1,clip_r2)
    with cf.ThreadPoolExecutor(workers) as ex:metrics=list(ex.map(clean,rows))
    keys='sample raw_pairs kept_pairs removed_pairs raw_bases kept_bases'.split()
    write_tsv(out/'qc.tsv',keys,([r[k] for k in keys] for r in metrics))
    outputs=['samples.tsv','qc.tsv','start.json']
    for r in rows:
        outputs.extend('qc/'+r['sample']+'/'+f for f in ['qc.json','fastp.json','fastp.html','ids.tsv.gz','R1.fq.gz','R2.fq.gz'])
    verified={f:digest(out/f) for f in outputs}
    save(out/'trim.json',dict(inputs=inputs,files=verified,summary=metrics))
    def mates(i):return ','.join(str(out/'qc'/r['sample']/('R%d.fq.gz'%i)) for r in rows)
    args=[executable('Trinity'),'--seqType','fq','--left',mates(1),'--right',mates(2),
          '--CPU',str(threads),'--max_memory',str(memory)+'G','--min_kmer_cov',str(kmer_min),
          '--min_contig_length','200','--no_version_check','--output',str(out/'trinity_out')]
    if strand!='U':args.extend(['--SS_lib_type',strand])
    if not normalize:args.append('--no_normalize_reads')
    if dispatcher:
        script=out/'dispatch.sh'
        script.write_text('#!/bin/bash\nset -eu\ntest "$#" -eq 1\nexec '+shlex.quote(executable(dispatcher))+' -c "$1" -CPU '+str(threads)+' -v -shuffle\n')
        script.chmod(0o700)
        args.extend(['--grid_exec',str(script)])
    env=dict(os.environ,OMP_NUM_THREADS=str(threads),OPENBLAS_NUM_THREADS='1')
    run(args,out,'trinity.log',env)
    final='trinity_out.Trinity.fasta'
    before='trinity_out/Trinity.tmp.fasta'
    stats={k:reference(out/k) for k in [final,before]}
    require(stats[before]['records']>=stats[final]['records'],'Unexpected Trinity filter totals')
    require(inputs['sheet']==digest(sheet) and raw==hashes(rows) and sources()==src and
            all(digest(out/k)==v for k,v in verified.items()),'Inputs changed during assembly')
    verified.update({k:digest(out/k) for k in [final,before,'trinity.log','trim.json','trinity_out.Trinity.fasta.gene_trans_map']})
    result=dict(version=VERSION,sources=src,inputs=inputs,parameters=params,tools=tools,summary=metrics,
                trinity=args,final=stats[final],unfiltered=stats[before],outputs=verified)
    save(out/'assembly.json',result)
    return result
