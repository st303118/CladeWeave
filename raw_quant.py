"""Quantify each cleaned paired library against the complete transcript FASTA."""
import concurrent.futures as cf
import math
import os
from pathlib import Path

import lineage_de as de
import raw_assembly as ra
from envrna import sequences, write_tsv
from search import require, digest

FINAL = 'trinity_out.Trinity.fasta'
QUANT_FILES = ('quant.sf', 'aux_info/meta_info.json', 'lib_format_counts.json')


def reference_name(a):
    return 'input.fasta' if a.get('kind') == 'provided' else FINAL


def checked(folder):
    """Check an assembly before reuse. A failed or incomplete run is never resumed."""
    a = ra.validate_assembly(folder)
    files = a['outputs']
    needed = {'samples.tsv', 'qc.tsv', FINAL, 'trinity_out/Trinity.tmp.fasta',
              FINAL + '.gene_trans_map', 'start.json', 'trim.json', 'trinity.log'}
    fasta = reference_name(a)
    if fasta != FINAL:
        require(a['inputs'].get('provided') == a['final'], 'Missing provided reference identity')
        needed = {'samples.tsv','qc.tsv',fasta,'start.json','trim.json'}
    names = [s['sample'] for s in de.table(folder/'samples.tsv')]
    require(names and len(set(names)) == len(names) and all(ra.ID.fullmatch(n) for n in names)
            and names == [x['sample'] for x in a['summary']], 'Assembly library mismatch')
    for s in names:
        needed.update('qc/'+s+'/'+k for k in ['R1.fq.gz','R2.fq.gz','qc.json','ids.tsv.gz','fastp.json','fastp.html'])
    require(needed == set(files) and files[fasta] == a['final']['sha256']
            and a['final'] == ra.reference(folder/fasta), 'Missing or different reference')
    require(ra.load(folder/'trim.json')['summary'] == a['summary'] and
            ra.load(folder/'start.json')['inputs'] == a['inputs'], 'Assembly metadata mismatch')
    return a


def verify_library(folder, features, kept, orientation):
    m = ra.load(folder/'aux_info/meta_info.json')
    lib = ra.load(folder/'lib_format_counts.json')
    # Salmon 1.10.3 uses num_valid_targets. This workflow builds an index without decoys.
    require(m.get('num_valid_targets') == len(features) and m.get('num_decoy_targets') == 0 and
            ('num_targets' not in m or m['num_targets'] == len(features)),
            'Unexpected Salmon targets or decoys')
    require(m['num_processed'] == kept
            and m['library_types'] == [orientation] and lib['expected_format'] == orientation,
            'Wrong paired fragment count, library format or index')
    mapped = m['num_mapped']
    require(type(mapped) is int and 0 < mapped <= kept and
            math.isclose(100*mapped/kept, m['percent_mapped'], abs_tol=0.02),
            'Invalid mapped fragment count')
    seen = set()
    total = 0.
    for r in de.table(folder/'quant.sf'):
        name = r['Name']
        require(name not in seen and name in features and features[name] == int(r['Length']),
                'Quantified reference does not match the FASTA')
        seen.add(name)
        n, e, t = (float(r[k]) for k in ('NumReads','EffectiveLength','TPM'))
        require(all(math.isfinite(x) for x in (n,e,t)) and n >= 0 and e > 0 and t >= 0,
                'Invalid Salmon estimate')
        total += n
    # Salmon prints NumReads to three decimal places per feature.
    require(len(seen) == len(features) and abs(total-mapped) <= .0005*len(features)+.01,
            'Missing quantified targets or fragment mass mismatch')
    ratio = lib.get('compatible_fragment_ratio')
    require(isinstance(ratio,(float,int)) and math.isfinite(ratio) and 0 <= ratio <= 1,
            'Missing or invalid observed strand compatibility')
    return dict(compatible_ratio=ratio,kept_pairs=kept, mapped_pairs=mapped, estimated=round(total, 4),
                format=orientation, percent_mapped=round(100*mapped/kept, 4))


def quantify(assembly, out, threads, workers=1):
    require(not out.is_symlink(), 'Use a fresh output directory')
    assembly, out = assembly.resolve(), out.resolve()
    require(1 <= workers <= threads <= int(os.getenv('SLURM_CPUS_PER_TASK', threads)), 'Invalid thread budget')
    source = digest(assembly/'assembly.json')
    a = checked(assembly)
    fasta = assembly/reference_name(a)
    orient = ra.TYPES[a['inputs']['orientation']['strand']]
    ref = {k:len(s) for k,s in sequences(fasta)}
    tools = ra.versions(['salmon'])
    out.mkdir(parents=True)
    index = out/'index'
    ra.run(['salmon','index','-t',fasta,'-i',index,'-k','25','--keepDuplicates','-p',threads],out,'index.log')

    def one(q):
        sample = q['sample']
        directory = out/sample
        reads = assembly/'qc'/sample
        ra.run(['salmon','quant','-i',index,'-l',orient,'-1',reads/'R1.fq.gz','-2',reads/'R2.fq.gz',
                '-p',threads//workers,'--validateMappings','--seqBias','-o',directory],out,sample+'.log')
        return dict(sample=sample, orientation_basis=a['inputs']['orientation']['basis'], **verify_library(directory, ref, q['kept_pairs'], orient))

    with cf.ThreadPoolExecutor(workers) as pool:
        rows = list(pool.map(one, a['summary']))
    write_tsv(out/'quant.tsv', list(rows[0]), (list(r.values()) for r in rows))
    de.matrices(assembly/'samples.tsv', out, out/'matrices')
    paths = ['quant.tsv','matrices/run.json','matrices/NumReads.tsv','matrices/EffectiveLength.tsv']
    paths.extend(r['sample']+'/'+f for r in rows for f in QUANT_FILES)
    require(source == digest(assembly/'assembly.json') and a == checked(assembly), 'Assembly changed')
    receipt = dict(version=ra.VERSION, source=digest(Path(__file__)), assembly=source, tools=tools, samples=rows,
                   outputs={k:digest(out/k) for k in paths})
    ra.save(out/'quantification.json',receipt)
    return receipt


def validate(assembly, out):
    receipt = ra.load(out/'quantification.json')
    require(receipt['version'] == ra.VERSION and receipt['source'] == digest(Path(__file__)) and
            receipt['assembly'] == digest(assembly/'assembly.json') and
            {'quant.tsv','matrices/run.json','matrices/NumReads.tsv','matrices/EffectiveLength.tsv'} <= receipt['outputs'].keys()
            and all(digest(out/k) == h for k,h in receipt['outputs'].items()), 'Quantification changed')
    return receipt
