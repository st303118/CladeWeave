#!/usr/bin/env python3
"""Create a second, lower-confidence profile from a completed two-source annotation."""
import argparse
from collections import Counter
import csv
import gzip
from itertools import zip_longest
import json
import math
from pathlib import Path

import envrna
from confidence import TIERS
from search import digest, require, staging

VERSION = '0.4.0-dev'
REASONS = ('extended_alignment', 'short_fragment')
UPPER = TIERS[:2]


def recovery(r):
    """Use only alignment information. Never use the target name or sample counts."""
    group = r['info:candidate']
    if (r['info:tier'] != 'tentative' or r['info:decision'] != 'limited_single_source'
            or not group or group in envrna.RESERVED or r['info:protein_call'] != group
            or r['info:near_groups'] != group or r['info:reason'] != 'consistent_group'
            or r['info:compartment_keyword'] != '0'
            or (r['info:nt_call'], r['info:nt_state']) not in
            {('no_hit','no_alignment'), ('unresolved','limited_alignment')}
            or r['info:nt_group_window'] not in ('', group)):
        return ''
    identity, query, subject, e = (float(r['info:'+k]) for k in
                                    ['pident','query_coverage','protein_coverage','evalue'])
    length = int(r['info:aligned_aa'])
    require(0 <= identity <= 100 and length > 0 and 0 < query <= 1 and
            0 < subject <= 1 and 0 <= e <= 1e-5, 'Invalid protein statistics')
    if length >= 100 and identity >= 35 and query >= .65 and subject >= .50 and e <= 1e-20:
        return REASONS[0]
    if 40 <= length < 60 and identity >= 50 and query >= .70 and e <= 1e-9:
        return REASONS[1]
    return ''


def verified(path):
    before = digest(path/'run.json')
    m = json.loads((path/'run.json').read_text())
    require(m['mode'] in ('both','exploratory','focal'), 'Invalid mode')
    modes = ('focal','exploratory') if m['mode']=='both' else (m['mode'],)
    require(set(modes)==set(m['manifests']) and bool(m['target'])==('focal' in modes),
            'Incorrect mode or target')
    require('evidence.tsv.gz' in m['outputs'] and
            ('focal' not in modes or 'target_matches.tsv' in m['outputs']), 'Missing input binding')
    for name,value in m['outputs'].items():
        require(name==Path(name).name and digest(path/name)==value,'Damaged output '+name)
    for mode in modes:
        directory = path/mode
        require(digest(directory/'manifest.json')==m['manifests'][mode], 'Manifest mismatch')
        saved = json.loads((directory/'manifest.json').read_text())
        require(saved['mode']==mode and saved['target']==(m['target'] if mode=='focal' else None)
                and saved['sha256']['fasta']==m['input_sha256']['fasta']
                and saved['sha256']['evidence']==m['outputs']['evidence.tsv.gz']
                and saved['profile']['lineages']==m['counts']['lineage'], 'Profile disagreement')
        for name,h in saved['output_sha256'].items():
            require(name==Path(name).name and digest(directory/name)==h, 'Damaged profile '+name)
    require(before==digest(path/'run.json'),'Run record changed')
    return before,m


def run(fasta, baseline, out):
    baseline_sha, old = verified(baseline)
    identity = digest(fasta)
    require('nt_search' in old and old['input_sha256']['fasta']==identity==
            old['nt_search']['fasta']==old['search']['fasta_sha256']
            and old['nt_search']['reference']==old['input_sha256']['nucleotide']
            and old['search']['reference_sha256']==old['db']['source_sha256']
            and old['search']['db_sha256']==old['db']['output_sha256'],
            'Provide the original FASTA and a protein plus nucleotide run')
    target = old['target']
    counts, tiers, previous, reasons, added = (Counter() for _ in range(5))
    with staging(out) as stage:
        ev = stage/'evidence.tsv.gz'
        with gzip.open(baseline/'evidence.tsv.gz','rt') as f, gzip.open(ev,'wt',compresslevel=3) as dest, \
             gzip.open(stage/'recovered.tsv.gz','wt',compresslevel=3) as changes:
            rows = csv.DictReader(f,delimiter='\t',strict=True)
            head = rows.fieldnames
            require(head[:8]==['transcript_id','length_nt','call:combined','info:tier','info:candidate',
                                'info:decision','info:protein_call','info:nt_call'] and
                    len(head)==len(set(head)) and sum(k.startswith('call:') for k in head)==1,
                    'Expected combined evidence')
            output = csv.writer(dest,delimiter='\t',lineterminator='\n')
            output.writerow(head[:2]+['call:sensitive']+head[3:]+['info:baseline','info:recovery'])
            changed = csv.writer(changes,delimiter='\t',lineterminator='\n')
            keys = 'best_accession best_taxid pident aligned_aa query_coverage protein_coverage evalue'.split()
            changed.writerow(['transcript_id','candidate','recovery']+keys)
            for seq,r in zip_longest(envrna.sequences(fasta),rows):
                require(seq and r and None not in r and None not in r.values() and
                        seq[0]==r['transcript_id'] and str(len(seq[1]))==r['length_nt'],'FASTA order or length')
                tier,base,candidate = r['info:tier'],r['call:combined'],r['info:candidate']
                require(tier in TIERS and (tier=='unresolved')==(not candidate)
                        and candidate not in envrna.RESERVED and
                        base==(candidate if tier in UPPER else 'unresolved'), 'Invalid tier or original call')
                rule = recovery(r)
                group = candidate if rule else base
                if rule:
                    changed.writerow([seq[0],group,rule]+[r['info:'+k] for k in keys])
                    added[group,rule] += 1
                    reasons[rule] += 1
                output.writerow([seq[0],r['length_nt'],group]+[r[k] for k in head[3:]]+[base,rule])
                counts[group] += 1
                previous[base] += 1
                tiers[tier] += 1
        require(previous==old['counts']['lineage'] and tiers==old['counts']['tier']
                and sum(counts.values())==old['nt_search']['queries']==old['search']['transcripts']
                and previous['unresolved']-counts['unresolved']==sum(reasons.values()),'Conservation failure')
        envrna.write_tsv(stage/'changes.tsv',['lineage','baseline',*REASONS,'sensitive'],
            ([g,previous[g],*(added[g,k] for k in REASONS),counts[g]] for g in sorted(set(counts)|set(previous))))
        if target:
            import shutil
            shutil.copyfile(baseline/'target_matches.tsv',stage/'target_matches.tsv')
        manifests = {}
        for mode in old['manifests']:
            focal = mode=='focal'
            info = envrna.run(fasta,stage/mode,mode,ev,target if focal else None,identity,
                              stage/'target_matches.tsv' if focal else None)
            prev = json.loads((baseline/mode/'manifest.json').read_text())
            totals = info['profile']['assigned_fragments']
            expected = prev['profile']['assigned_fragments']
            require(info['assembly']==prev['assembly'] and info['profile']['lineages']==counts and
                    totals.keys()==expected.keys() and all(math.isclose(v,expected[k],abs_tol=1e-4,rel_tol=1e-12)
                    for k,v in totals.items()),'Assembly or fragment totals changed')
            manifests[mode] = digest(stage/mode/'manifest.json')
        require(baseline_sha==digest(baseline/'run.json') and
                old['outputs']['evidence.tsv.gz']==digest(baseline/'evidence.tsv.gz') and
                (not target or digest(stage/'target_matches.tsv')==old['outputs']['target_matches.tsv']),
                'Source changed during profiling')
        result = dict(version=VERSION,mode=old['mode'],target=target,baseline_sha256=baseline_sha,
                      input_sha256=old['input_sha256'],manifests=manifests,
                      counts=dict(lineage=counts,original_tiers=tiers,recovered=reasons),
                      code={p.name:digest(p) for p in Path(__file__).parent.glob('*.py')},
                      outputs={p.name:digest(p) for p in stage.iterdir() if p.is_file()})
        (stage/'run.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
        verified(stage)
    return result


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ('fasta','baseline','out'):
        cli.add_argument('--'+name,required=True,type=Path)
    print(json.dumps(run(**vars(cli.parse_args()))['counts'],indent=2))
