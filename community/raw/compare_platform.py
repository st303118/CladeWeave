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


def run(out):
    from refit import E, STUDIES, de, ra, study_result, summarize

    out.mkdir(parents=True)
    for study in STUDIES:
        study_result(study)
        p = E / study
        meta = ra.load(p / 'evidence.json')
        for mode in ('focal', 'exploratory'):
            name = f'{study}_{mode}'
            dest = out / name
            de.fit(p/'ranks', 'class', mode, p/'samples.tsv', p/'NumReads.tsv',
                   p/'EffectiveLength.tsv', dest, meta['taxid'] if mode == 'focal' else None, 1)
            summary = out / (name + '_report')
            summarize(dest, summary)
            for actual, suffix in [(dest/'fit/groups.tsv', '_groups.tsv'),
                                   (summary/'summary.tsv', '_summary.tsv')]:
                require(list(table(actual)) == list(table(p/(mode + suffix))),
                        f'{name} differs from the archive in {suffix}')
            with (out / (name + '_differences.tsv')).open('x', newline='') as f:
                report = csv.writer(f, delimiter='\t', lineterminator='\n')
                report.writerow(['id', 'method', 'contrast', 'field', 'archive', 'refit', 'absolute_difference'])
                n, diff = compare(p/(mode + '.tsv'), dest/'de.tsv', report)
            print(f'{name}: {n} rows, matching directions and calls. '
                  f'{sum(diff.values())} values outside the archived tolerance.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    run(parser.parse_args().out)
