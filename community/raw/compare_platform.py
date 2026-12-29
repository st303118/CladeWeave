"""Refit both public examples and distinguish changes in calls from numerical drift."""
import argparse
from collections import Counter
import csv
import math
from pathlib import Path

import sys

if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from lineage_de import table, require
from sample_design import design, read_samples


def indexed(path):
    rows = {}
    for row in table(path):
        key = (row['id'], row['method'], row['contrast'])
        require(key not in rows, f'Duplicate result in {path}: {key}')
        rows[key] = row
    require(rows, f'No model results in {path}')
    return rows


def compare(before, after, report):
    old, new = indexed(before), indexed(after)
    require(old.keys() == new.keys(), 'Model membership changed')
    differences = Counter()
    for key, row in old.items():
        other = new[key]
        require(row.keys() == other.keys(), 'Result columns changed')
        for field, x in row.items():
            y = other[field]
            if field not in ('log2FoldChange', 'p', 'within_group_bh', 'report_bh') or 'NA' in (x, y):
                require(x == y, f'Changed {field} at {key}: {x} vs {y}')
                continue
            a, b = float(x), float(y)
            require(math.isfinite(a) and math.isfinite(b), f'Nonfinite {field} at {key}')
            if field == 'log2FoldChange':
                require((a > 0) == (b > 0) and (a < 0) == (b < 0), f'Changed direction at {key}')
            else:
                require(0 <= b <= 1, f'Invalid {field} at {key}')
            # Use the same tolerances as the archived refit.py. Report all
            # discrepancies instead of stopping at the first one.
            if not math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-12):
                report.writerow((*key, field, x, y, abs(a - b)))
                differences[key[1], field] += 1
    return len(old), differences


def check_summary(summary, results, original=None):
    """Check every archived field and independently recount the finite tests."""
    rows = list(table(summary))
    if original is not None:
        archived = list(table(original))
        require(len(rows) == len(archived), f'Different group count in {summary}')
        for old, new in zip(archived, rows):
            require(new.keys() == old.keys() | {'primary_tested', 'sensitivity_tested'}
                    and all(new[k] == value for k, value in old.items()),
                    f'Original summary fields changed in {summary}')
    eligible, tested = Counter(), Counter()
    for r in indexed(results).values():
        key = r['taxid'], r['contrast'], r['method']
        eligible[key] += 1
        if r['p'] != 'NA':
            require(0 <= float(r['p']) <= 1, f'Invalid P value in {results}')
            tested[key] += 1
    seen = set()
    for row in rows:
        for role in ('primary', 'sensitivity'):
            key = row['taxid'], row['contrast'], row[role]
            require(key not in seen and key in eligible and int(row['eligible']) == eligible[key],
                    f'Wrong test inventory for {key}')
            seen.add(key)
            if role == 'primary':
                require(int(row['tested']) == tested[key], f'Wrong primary test count for {key}')
            if original is not None or role+'_tested' in row:
                require(int(row[role+'_tested']) == tested[key], f'Wrong {role} test count for {key}')
    require(seen == eligible.keys(), f'Incomplete model summary in {summary}')


def run(out):
    from refit import E, STUDIES, de, ra, study_result, summarize

    if out is not None:
        out.mkdir(parents=True)
    for study in STUDIES:
        study_result(study)
        p = E / study
        meta = ra.load(p / 'evidence.json')
        samples = read_samples(p/'samples.tsv')
        baseline, *contrasts = design(samples)
        features = {r['id'] for r in table(p/'ranks/assignments.tsv')}
        de.validate_matrices([r['sample'] for r in samples], features, p/'NumReads.tsv', p/'EffectiveLength.tsv')
        for mode in ('focal', 'exploratory'):
            archived = p/(mode+'.tsv')
            archived_summary = p/(mode+'_summary.tsv')
            require({(r['baseline'], r['contrast']) for r in table(archived)} == {(baseline, c) for c in contrasts},
                    f'Wrong archived contrasts for {study} {mode}')
            check_summary(archived_summary, archived)
            if out is None:
                continue
            name = f'{study}_{mode}'
            dest = out / name
            de.fit(p/'ranks', 'class', mode, p/'samples.tsv', p/'NumReads.tsv',
                   p/'EffectiveLength.tsv', dest, meta['taxid'] if mode == 'focal' else None, 1)
            summary = out / (name + '_report')
            summarize(dest, summary)
            require(list(table(dest/'fit/groups.tsv')) == list(table(p/(mode+'_groups.tsv'))),
                    f'{name} differs from the archived groups')
            check_summary(summary/'summary.tsv', dest/'de.tsv', archived_summary)
            with (out / (name + '_differences.tsv')).open('x', newline='') as f:
                report = csv.writer(f, delimiter='\t', lineterminator='\n')
                report.writerow(['id', 'method', 'contrast', 'field', 'archive', 'refit', 'absolute_difference'])
                n, diff = compare(archived, dest/'de.tsv', report)
            print(f'{name}: {n} rows, matching directions and calls. '
                  f'{sum(diff.values())} values outside the archived tolerance.', flush=True)
    if out is None:
        print('Current code accepted both archived public designs, profiles and model tables.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group(required=True)
    options.add_argument('--out', type=Path, help='Refit both studies into this new directory')
    options.add_argument('--check-inputs', action='store_true', help='Validate saved inputs and results without R')
    run(parser.parse_args().out)
