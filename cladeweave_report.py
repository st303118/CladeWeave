"""Render a standalone HTML summary from completed CladeWeave output tables."""
from collections import Counter, defaultdict
import csv
from heapq import heappush, heappushpop, nsmallest
from html import escape
import json
import math
import os
from pathlib import Path
from urllib.parse import quote

from cladeweave_version import __version__


STYLE = """
*{box-sizing:border-box}body{margin:0;color:#183337;background:#fcfcf8;font:16px/1.55 system-ui,sans-serif}
header,main,footer{width:min(1060px,92vw);margin:auto}header{border-top:6px solid #126c62;padding-top:2rem}
h1,h2,h3,p,figure{margin:0 0 .8rem}h1,h2{font:normal clamp(2.2rem,5vw,3.4rem)/1.12 Georgia,serif}
h2{font-size:1.85rem}h3{font-size:1.12rem;margin-top:1.5rem}p,figcaption{max-width:85ch}
.brand{font-size:.9rem;letter-spacing:.06em;color:#0a645b}a{color:#065c61;text-underline-offset:.23em}
nav,dl,ul{display:flex;gap:1.3rem;flex-wrap:wrap}nav,footer{font-size:.92rem}
dl{padding:1.2rem;background:#e9f3ee;gap:1rem 3rem}dt,figcaption,small{color:#435f60;font-size:.9rem}
dd{font:600 1.8rem/1.3 system-ui;margin:0;color:#0d5b51}dl,table{font-variant-numeric:tabular-nums}
section,footer{padding:2rem 0;margin-top:1.4rem;border-top:1px solid #b6cac4}
.scroll{overflow:auto;margin:1rem 0}table{width:100%;border-collapse:collapse;font-size:.9rem}
th,td{border-bottom:1px solid #d6e2de;text-align:right;padding:.55rem .65rem}
thead th{background:#eef3f0;vertical-align:bottom}th:first-child,caption{text-align:left}
caption{font-weight:650;padding-bottom:.55rem}tbody th{font-weight:500}td,th,p,h3,a{overflow-wrap:anywhere}
th{min-width:5.5rem}th:first-child{min-width:9rem}td{white-space:nowrap}
tr:hover{background:#f2f6f5}.bar{height:.62em;display:block;background:#137c70}
.track{width:42%;background:#edf3ef;background-clip:content-box}
summary{color:#065c61;cursor:pointer;font-weight:600}
figure{background:white;padding:1rem;border:1px solid #dae6e1;break-inside:avoid}
svg{width:100%;max-width:800px;margin:auto;display:block;font-size:14px;fill:#294749}
ul{list-style:none;padding:0;gap:.5rem 1.6rem}li{max-width:100%}
:focus-visible{outline:3px solid #a64619;outline-offset:-2px}
@media print{body{background:white;font-size:11pt}nav{display:none}h2,h3{break-after:avoid}
table{font-size:8pt}th,th:first-child{min-width:0}th,td{padding:3pt}.scroll{overflow:visible}tr{break-inside:avoid}}
"""


def _read(path):
    with path.open(encoding='utf-8', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        fields = reader.fieldnames
        if not fields or not all(fields) or len(set(fields)) != len(fields):
            raise ValueError(f'Invalid header in {path}')
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f'Incomplete row in {path}')
            yield row


def _json(path):
    return json.loads(path.read_text(encoding='utf-8')) if path.is_file() else {}


def _first(*paths):
    return next((p for p in paths if p.is_file()), None)


def _html(value):
    return escape(str(value))


def _table(title, headings, rows, extras=None):
    """Escape all labels and values. Optional graphics come from internal renderers."""
    lines = [f'<div class="scroll" tabindex="0" role="region" aria-label="{_html(title)}">'
             f'<table><caption>{_html(title)}</caption><thead><tr>']
    lines.extend(f'<th scope="col">{_html(h)}</th>' for h in headings)
    lines.append('</tr></thead><tbody>')
    for row in rows:
        lines.append(f'<tr><th scope="row">{_html(row[0])}</th>')
        lines.extend(f'<td>{_html(v)}</td>' for v in row[1:])
        if extras:
            lines.append(extras(row))
        lines.append('</tr>')
    return ''.join(lines) + '</tbody></table></div>'


def _composition(path):
    channels, lineages, features = Counter(), Counter(), {}
    bases = 0
    for row in _read(path):
        key, group = row['transcript_id'], row['lineage']
        coding, recovery = row.get('coding_candidate'), row.get('recovery_candidate')
        primary = group != 'unresolved'
        if not key or key in features or not group or sum((primary, bool(coding), bool(recovery))) > 1:
            raise ValueError('Missing, duplicate or overlapping transcript assignments')
        channel = 'primary' if primary else 'coding' if coding else 'recovery_only' if recovery else 'unresolved'
        features[key] = channel
        channels[channel] += 1
        if primary:
            lineages[group] += 1
        bases += int(row.get('length_nt', 0))
    total = len(features)
    if not total:
        raise ValueError('No classified transcripts')
    rows = [('Primary', channels['primary']), ('Coding only', channels['coding']),
            ('Recovery only', channels['recovery_only']), ('Unresolved', channels['unresolved'])]

    def counts(title, label, items):
        def bar(r):
            return f'<td class="track"><span class="bar" style="width:{100 * r[1] / total:.4f}%"></span></td>'
        return _table(title, [label, 'Transcripts', 'Share', 'Share of assembly'],
                      [(name, n, f'{n / total:.1%}') for name, n in items], bar)

    body = counts('Evidence channels', 'Channel', rows)
    if lineages:
        body += counts('Primary lineage composition', 'Lineage', lineages.most_common())
    body += ('<p>Each transcript contributes once to the evidence channels. All percentages use the full '
             'assembly. Only primary transcripts with support at the requested rank can enter expression '
             'tests. Reference coverage affects these assignments. Transcript counts cannot establish '
             'species identity or organism abundance.</p>')
    return body, features, channels['primary'], bases


def _rank_counts(analysis, total, primary):
    ranks = _json(analysis / 'ranks/run.json').get('ranks', {})
    if not ranks:
        return ''
    rows = []
    for rank in ('phylum', 'class', 'order', 'family', 'genus'):
        if rank in ranks:
            counts = ranks[rank]
            assigned = total - counts.get('unassigned', 0)
            if sum(counts.values()) != total or not 0 <= assigned <= primary:
                raise ValueError('Inconsistent rank assignment counts')
            rows.append([rank.capitalize(), len(counts) - int('unassigned' in counts),
                         f'{assigned:,}', f'{assigned / total:.1%}'])
    return ('<details><summary>Assignments by taxonomic rank</summary>' +
            _table('Each rank uses the full assembly as its denominator',
                   ['Rank', 'Distinct taxa', 'Assigned transcripts', 'Share'], rows) + '</details>')


def _samples(root, analysis, matrix):
    paths = [_first(root / 'assembly/samples.tsv', root / 'samples.tsv'),
             analysis / 'focal/samples.tsv', analysis / 'exploratory/samples.tsv',
             root / 'assembly/qc.tsv', root / 'quant/quant.tsv']
    records = {}
    for path in paths:
        if not path or not path.is_file():
            continue
        seen, expected = set(), set(records)
        for row in _read(path):
            s = row['sample']
            if not s or s in seen:
                raise ValueError(f'Invalid sample IDs in {path}')
            seen.add(s)
            info = records.setdefault(s, {})
            for k in ('condition', 'raw_pairs', 'kept_pairs', 'mapped_pairs', 'format', 'compatible_ratio'):
                if k in row:
                    if k in info and info[k] != row[k]:
                        raise ValueError(f'Conflicting {k} for {s}')
                    info[k] = row[k]
        if not seen or (expected and expected != seen):
            raise ValueError(f'Sample sets differ in {path}')
    if matrix:
        first = next(_read(matrix), {})
        names = list(first)[1:]
        if not names or next(iter(first)) != 'id' or (records and set(names) != records.keys()):
            raise ValueError('Invalid count matrix or mismatched sample IDs')
        for name in names:
            records.setdefault(name, {})
    return records


def _qc(samples):
    first = next(iter(samples.values()))
    headers = ['Sample', 'Condition']
    if 'raw_pairs' in first:
        headers += ['Raw pairs', 'Retained', 'Retained %']
    if 'mapped_pairs' in first:
        headers += ['Mapped pairs', 'Mapped %']
    if 'compatible_ratio' in first:
        headers += ['Format', 'Compatible %']
    rows = []
    for sample, info in samples.items():
        row = [sample, info.get('condition', 'Unknown')]
        kept = int(info.get('kept_pairs', 0))
        if 'raw_pairs' in info:
            raw = int(info['raw_pairs'])
            row += [f'{raw:,}', f'{kept:,}', f'{kept / raw:.1%}' if raw else 'NA']
        if 'mapped_pairs' in info:
            mapped = int(info['mapped_pairs'])
            row += [f'{mapped:,}', f'{mapped / kept:.1%}' if kept else 'NA']
        if 'compatible_ratio' in info:
            row += [info['format'], f'{float(info["compatible_ratio"]):.1%}']
        rows.append(row)
    body = _table('Library quality control' if len(headers) > 2 else 'Library design', headers, rows)
    if 'mapped_pairs' in first:
        body += '<p>Mapping percentages use retained pairs. Compatibility measures agreement with the specified Salmon library format.</p>'
    return body


def _volcano(points):
    """Plot the report-wide adjusted P values. Merge only overlapping screen coordinates."""
    xlim = max(1, math.ceil(max(abs(x) for _, _, x, _ in points)))
    ylim = max(2, math.ceil(-math.log10(max(min(p[0] for p in points), 1e-30))))
    x = lambda v: 390 + 310 * (v / xlim)
    y = lambda v: 277 - 248 * (v / ylim)
    up = sum(q < .05 and fc > 0 for q, _, fc, _ in points)
    down = sum(q < .05 and fc < 0 for q, _, fc, _ in points)
    description = f'Volcano plot of {len(points):,} tests with adjusted P values. {up:,} higher and {down:,} lower at BH &lt; 0.05.'
    svg = [f'<figure><svg role="img" aria-label="{description}" viewBox="0 0 740 342">'
           f'<title>{description}</title><g text-anchor="middle">']
    for i in range(5):
        value = i * ylim / 4
        svg.append(f'<path d="M80 {y(value)}h620" stroke="#dfe9e6"/>'
                   f'<text x="53" y="{y(value)+5}">{value:g}</text>'
                   f'<text x="{80+i*155}" y="303">{(i-2)*xlim/2:g}</text>')
    svg.append(f'<path d="M390 29V277M80 {y(-math.log10(.05)):.2f}h620" stroke="#466562" stroke-dasharray="5 4"/>'
               '<text x="390" y="333">log₂ fold change</text>'
               '<text transform="translate(16 153) rotate(-90)">−log₁₀ adjusted P</text></g>')
    dots = defaultdict(set)
    for q, _, fc, _ in points:
        color = '#859698' if q >= .05 else '#a13f10' if fc > 0 else '#14639b'
        dots[color].add((round(x(fc)), round(y(-math.log10(max(q, 1e-30))))))
    for color in ('#859698', '#14639b', '#a13f10'):
        if dots[color]:
            path = ''.join(f'M{a} {b}h.1' for a, b in sorted(dots[color]))
            svg.append(f'<path d="{path}" stroke="{color}" stroke-width="5" stroke-linecap="round" opacity=".84"/>')
    note = ' Values below 10⁻³⁰ appear at the upper limit.' if min(p[0] for p in points) < 1e-30 else ''
    svg.append(f'</svg><figcaption>{description} The horizontal line marks the cutoff. '
               f'Overlapping points may coincide.{note}</figcaption></figure>')
    return ''.join(svg)


def _mode(directory, mode, status, features, plots):
    report, fit = directory / (mode + '_report'), directory / mode
    if status == 'no_target_assignments':
        return '<p>No primary transcripts matched the focal taxon at the requested rank. No expression tests ran.</p>'
    if not report.exists() and not fit.exists() and not status:
        return ''
    summary = report / 'summary.tsv'
    paired = report / 'paired.tsv'
    rank = _json(fit / 'run.json').get('rank', '')
    primary = _json(report / 'review.json').get('primary', 'QL')
    family = 'within the focal taxon' if mode == 'focal' else 'across all fitted taxa'
    body = f'<p>Benjamini–Hochberg (BH) adjustment applies {family} for each contrast and method separately.</p>'
    results = list(_read(summary)) if summary.is_file() else []
    if results:
        primary = results[0]['primary']
    source = _first(paired, fit / 'de.tsv')
    groups = defaultdict(list)
    sensitivity = Counter()
    if source:
        for r in _read(source):
            if source != paired and r['method'] != primary:
                continue
            if features.get(r['id']) != 'primary':
                raise ValueError('Unclassified or nonprimary transcript in expression tests')
            if source == paired and 'sensitivity_p' in r:
                sensitivity[r['taxid'], r['contrast']] += r['sensitivity_p'] != 'NA'
            q = r['primary_report_bh'] if source == paired else r['report_bh']
            if q == 'NA':
                continue
            q = float(q)
            fc = float(r['primary_log2FC'] if source == paired else r['log2FoldChange'])
            if not (0 <= q <= 1 and math.isfinite(fc)):
                raise ValueError('Invalid expression test')
            groups[r['contrast'], r['baseline']].append((q, r['id'], fc, r['taxid']))
    if results:
        other = results[0]['sensitivity']
        rows = []
        for r in results:
            tested = r.get('sensitivity_tested', sensitivity.get((r['taxid'], r['contrast']), 'NA'))
            rows.append([r['taxid'], r['contrast'], r['eligible'], r.get('primary_tested', r.get('tested')),
                         r['calls'], tested, r['sensitivity_calls'], r['shared_same_direction']])
        body += _table('Results by taxon', [rank.capitalize() + ' ID' if rank else 'Taxon ID', 'Contrast',
                       'Eligible', primary + ' tested', primary + ' calls', other + ' tested',
                       other + ' calls', 'Both, same sign'], rows)
    skipped = report / 'skipped.tsv'
    if not groups and not results:
        if status == 'tested' or (not source and not summary.exists() and not skipped.exists() and not status):
            raise ValueError(f'Missing {mode} expression test results')
        body += '<p>No estimable groups. No expression tests ran.</p>'
    for (contrast, baseline), points in groups.items():
        title = f'{mode.capitalize()} · {contrast} vs {baseline} · {primary}'
        body += f'<h3>{_html(title)}</h3>' + _volcano(points)
        plots.append((title, nsmallest(12, points)))
    if skipped.is_file():
        rows = [[r['taxid'], r['selected'], r['eligible'], r['reason'].replace('_', ' ')] for r in _read(skipped)]
        if rows:
            body += _table('Groups excluded before fitting', ['Taxon ID', 'Selected', 'Eligible', 'Reason'], rows)
    return body


def _heatmaps(matrix, samples, features, plots):
    wanted = {r[1] for _, rows in plots for r in rows}
    data, totals, seen, abundant = {}, Counter(), set(), []
    for row in _read(matrix):
        key = row['id']
        if key in seen or key not in features:
            raise ValueError('Duplicate or unknown count matrix ID')
        seen.add(key)
        counts = [float(row[s]) for s in samples]
        if any(v < 0 or not math.isfinite(v) for v in counts):
            raise ValueError('Invalid fragment estimate')
        for name, count in zip(samples, counts):
            totals[name] += count
        if key in wanted:
            data[key] = counts
        elif not wanted and features[key] == 'primary':
            push = heappush if len(abundant) < 12 else heappushpop
            push(abundant, (sum(counts), key, counts))
    if len(seen) != len(features):
        raise ValueError('Count matrix does not cover the full assembly')
    if abundant:
        data = {key: row for _, key, row in sorted(abundant, reverse=True)}
        plots = [('Primary transcripts with the most estimated fragments', [(None, k, None, '') for k in data])]
    if not data:
        return ''
    body = ('<p>Cells show estimated fragments per million across the full assembly. Blue indicates lower '
            'and orange higher log₂(1 + fragments per million) than the transcript mean across samples. '
            'These descriptive values omit the length and normalization factors used for testing.</p>')
    colors = ['#99cbe4', '#d2e8f4', '#f1f3ef', '#f8e3c9', '#f6b783']

    def cells(row):
        values = [v / totals[s] * 1e6 if totals[s] else None for s, v in zip(samples, data[row[0]])]
        logs = [math.log2(1 + v) for v in values if v is not None]
        mean = sum(logs) / len(logs) if logs else 0
        result = []
        for value in values:
            if value is None:
                result.append('<td>NA</td>')
            else:
                delta = math.log2(1 + value) - mean
                color = colors[max(0, min(4, 2 + round(2 * delta)))]
                result.append(f'<td style="background:{color}">{value:,.2f}</td>')
        return ''.join(result)

    for title, points in plots:
        heads = ['Transcript']
        rows = [[k] for _, k, _, _ in points]
        if points[0][0] is not None:
            title += ' · lowest adjusted P values'
            heads += ['Taxon ID', 'log₂ FC', 'BH']
            rows = [[k, tax, f'{fc:+.2f}', f'{q:.3g}'] for q, k, fc, tax in points]
        heads.extend(f'{s} ({d["condition"]})' if d.get('condition') else s for s, d in samples.items())
        body += _table(title, heads, rows, cells)
    return body


def render(root: Path, output: Path) -> Path:
    """Write a new report. Keep source links relative to its actual directory."""
    root, output = Path(root).resolve(), Path(output)
    if output.exists() or output.is_symlink():
        raise FileExistsError(f'Choose a new report path: {output}')
    transcripts = _first(root / 'classification/summary/transcripts.tsv', root / 'summary/transcripts.tsv',
                         root / 'transcripts.tsv')
    if not transcripts:
        raise ValueError('Missing classification summary transcripts.tsv')
    analysis = root / 'analysis' if (root / 'analysis').is_dir() else root
    matrix = _first(root / 'quant/matrices/NumReads.tsv', analysis / 'matrices/NumReads.tsv')
    meta = _json(transcripts.parent / 'summary.json')
    receipt = _json(analysis / 'analysis.json')
    samples = _samples(root, analysis, matrix)
    composition, features, nprimary, bases = _composition(transcripts)
    metrics = [('Transcripts', len(features)), ('Primary', nprimary)]
    if bases:
        metrics.append(('Assembled bases', bases))
    if samples:
        metrics.append(('Libraries', len(samples)))
    composition += _rank_counts(analysis, len(features), nprimary)
    sections = [('composition', 'Lineage assignments', composition)]
    if samples:
        sections.append(('libraries', 'Libraries', _qc(samples)))
    plots = []
    modes = []
    for mode in ('focal', 'exploratory'):
        status = receipt.get('analyses', {}).get(mode, {}).get('status')
        body = _mode(analysis, mode, status, features, plots)
        if body:
            modes.append((mode, mode.capitalize() + ' analysis', body))
    if modes:
        sections.append(('expression', 'Differential expression',
                         '<p>Tests estimate relative transcript abundance within each assigned lineage. '
                         'Species turnover can change these estimates. Calls use adjusted P &lt; 0.05. '
                         'The edgeR quasi-likelihood (QL) and DESeq2 Wald tests use the same samples, '
                         'so agreement is not independent validation. NA indicates unavailable values.</p>'))
        sections.extend(modes)
    if matrix:
        heat = _heatmaps(matrix, samples, features, plots)
        if heat:
            sections.append(('heatmap', 'Expression heatmap', heat))
    files = [transcripts, transcripts.parent / 'summary.json', root / 'assembly/qc.tsv', root / 'quant/quant.tsv',
             root / 'assembly/samples.tsv', root / 'samples.tsv', analysis / 'analysis.json',
             analysis / 'ranks/assignments.tsv', analysis / 'ranks/run.json', analysis / 'representation.tsv', matrix]
    for mode, _, _ in modes:
        files.extend([analysis / mode / 'de.tsv', analysis / mode / 'fit/groups.tsv', analysis / mode / 'samples.tsv'])
        files.extend(analysis / (mode + '_report') / name for name in ('summary.tsv', 'paired.tsv', 'skipped.tsv'))
    links = []
    for path in files:
        if path and path.is_file():
            url = quote(os.path.relpath(path, output.parent.resolve()))
            links.append(f'<li><a href="{url}">{_html(path.relative_to(root))}</a></li>')
    sections.append(('files', 'Source files', '<ul>' + ''.join(links) + '</ul>'))
    settings = [root.name, receipt.get('mode', meta.get('mode')), receipt.get('target', meta.get('target')),
                receipt.get('rank'), receipt.get('taxid')]
    subtitle = ' · '.join(_html(item) for item in settings if item)
    numbers = ''.join(f'<div><dt>{label}</dt><dd>{n:,}</dd></div>' for label, n in metrics)
    nav = ''.join(f'<a href="#{key}">{heading}</a>' for key, heading, _ in sections)
    body = ''.join(f'<section id="{key}"><h2>{title}</h2>{html}</section>' for key, title, html in sections)
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>CladeWeave · {_html(root.name)}</title><style>{STYLE}</style></head>
<body><header id="top"><strong class="brand">CladeWeave v{_html(__version__)}</strong>
<h1>Transcriptome report</h1><p>{subtitle}</p><dl>{numbers}</dl>
<nav aria-label="Report sections">{nav}</nav></header><main>{body}</main>
<footer><a href="#top">Back to top</a> · Charts are embedded. File links require the original run directory.</footer>
</body></html>"""
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('x', encoding='utf-8') as f:
        f.write(page)
    return output
