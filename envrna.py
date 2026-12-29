#!/usr/bin/env python3
"""Profile a preassembled nucleotide transcriptome using saved lineage calls."""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
import hashlib
import html
import json
import math
from pathlib import Path
import re
import shutil
import sys
import tempfile

VERSION = "0.1.0-dev"
DNA = re.compile(r"[ACGTURYSWKMBDHVN]+")
NO_CALL = {"unresolved", "no_hit"}
MIXED = {"mixed", "unknown_or_mixed"}
RESERVED = NO_CALL | MIXED | {"unassessed"}
csv.field_size_limit(16 * 1024 * 1024)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_text(path):
    return (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8-sig", newline=""
    )


def sequences(path):
    with read_text(path) as src:
        key, parts = None, []
        for line_no, line in enumerate(src, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if key is not None:
                    if not parts:
                        raise ValueError(f"Empty sequence for {key}")
                    yield key, "".join(parts)
                header = line[1:].split()
                if not header:
                    raise ValueError(f"Missing FASTA identifier on line {line_no}")
                key, parts = header[0], []
            else:
                line = line.upper()
                if key is None or not DNA.fullmatch(line):
                    raise ValueError(f"Invalid nucleotide FASTA on line {line_no}")
                parts.append(line)
        if not parts or key is None:
            raise ValueError("Empty FASTA or empty last record")
        yield key, "".join(parts)


def inspect_fasta(path):
    ids, lengths = {}, Counter()
    bases = gc = known = 0
    for key, seq in sequences(path):
        if key in ids:
            raise ValueError(f"Duplicate FASTA identifier {key}")
        n = len(seq)
        ids[key] = n
        lengths[n] += 1
        bases += n
        pair = seq.count("G") + seq.count("C")
        gc += pair
        known += pair + seq.count("A") + seq.count("T") + seq.count("U")
    cumulative = 0
    for n50 in sorted(lengths, reverse=True):
        cumulative += n50 * lengths[n50]
        if 2 * cumulative >= bases:
            break
    return ids, dict(transcripts=len(ids), bases=bases, shortest=min(lengths),
                     longest=max(lengths), n50=n50, ambiguous_bases=bases-known,
                     gc_percent_known=round(100*gc/known, 4) if known else None)


def interpret(calls):
    """Reduce comparable lineage labels without using the user's focal taxon."""
    if not calls:
        return "unassessed", "unassessed"
    named = set(calls) - RESERVED
    if len(named) > 1:
        return "unresolved", "conflict"
    if MIXED.intersection(calls):
        return "unresolved", "ambiguous"
    if not named:
        return "unresolved", "no_hit" if set(calls) == {"no_hit"} else "no_call"
    name = named.pop()
    return name, "agreement" if calls.count(name) > 1 else "single_source"


def role(group, target):
    if group in ("unresolved", "unassessed"):
        return group
    if target is None:
        return "lineage_candidate"
    return "target_candidate" if group == target else "other_candidate"


def valid_label(value):
    return (value and value == value.strip() and value.isprintable()
            and value[0] not in "=+-@" and value not in {".", "NA", "N/A"})


def table(path):
    with read_text(path) as f:
        rows = csv.reader(f, delimiter="\t", strict=True)
        header = next(rows, [])
        if header[:2] != ["transcript_id", "length_nt"] or len(set(header)) != len(header):
            raise ValueError("Expected unique headers starting with transcript_id and length_nt")
        fields = {"call": [], "fragments": [], "info": []}
        for i, field in enumerate(header[2:], 2):
            kind, sep, label = field.partition(":")
            if not sep or kind not in fields or not valid_label(label):
                raise ValueError(f"Invalid evidence field {field!r}")
            fields[kind].append(i)
        if not fields["call"]:
            raise ValueError("Evidence needs at least one call:SOURCE column")
        yield header, fields
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"Incorrect evidence field count at line {rows.line_num}")
            yield row


def write_tsv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def read_hits(path, ids, target):
    """Store any-match evidence independently of the comparative calls."""
    hits = {}
    with read_text(path) as f:
        rows = csv.reader(f, delimiter="\t", strict=True)
        if next(rows, []) != ["transcript_id", "length_nt", "target", "sources"]:
            raise ValueError("Invalid target hit header")
        for key, n, taxon, sources in rows:
            if key in hits or key not in ids or n != str(ids[key]):
                raise ValueError(f"Duplicate or unmatched target hit {key}")
            if taxon != target or not valid_label(sources):
                raise ValueError(f"Invalid target or sources for {key}")
            hits[key] = sources
    return hits


def process(out, ids, evidence, target, target_hits):
    hits = read_hits(target_hits, ids, target) if target_hits else {}
    overlap = Counter()
    if evidence:
        rows = table(evidence)
        header, fields = next(rows)
    else:
        header = ["transcript_id", "length_nt"]
        fields = {"call": [], "fragments": [], "info": []}
        rows = ([k, str(ids[k])] for k in list(ids))
    samples = [header[i].split(":", 1)[1] for i in fields["fragments"]]
    counts, status, roles = Counter(), Counter(), Counter()
    amounts = {s: defaultdict(float) for s in samples}
    target_seen = False
    with ExitStack() as stack:
        handle = stack.enter_context(gzip.open(out/"catalog.tsv.gz", "wt", newline="",
                                               encoding="utf-8", compresslevel=3))
        if target:
            focus = stack.enter_context(gzip.open(out/"target_evidence.tsv.gz", "wt",
                                                   newline="", encoding="utf-8"))
            focal = csv.writer(focus, delimiter="\t", lineterminator="\n")
            focal.writerow(["transcript_id","target","any_match_sources","lineage","basis","role"] +
                           [header[i] for i in fields["call"]])
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["transcript_id", "length_nt", "lineage", "basis", "role"] + header[2:])
        for row in rows:
            key = row[0]
            length = ids.pop(key, None)
            if length is None:
                raise ValueError(f"Unknown or duplicate evidence ID {key}")
            if row[1] != str(length):
                raise ValueError(f"Length mismatch for {key}")
            calls = [row[i] for i in fields["call"]]
            if not all(valid_label(x) and x != "unassessed" for x in calls):
                raise ValueError(f"Invalid call for {key}. Use unresolved for missing evidence.")
            if target in calls:
                target_seen = True
            group, basis = interpret(calls)
            if header[2:8] == ["call:combined","info:tier","info:candidate","info:decision",
                                "info:protein_call","info:nt_call"]:
                if len(calls)!=1 or row[3] not in {"corroborated","supported","tentative","unresolved"}:
                    raise ValueError("Malformed evidence tier for "+key)
                if (row[3] in {"corroborated","supported"}) != (group!="unresolved") or (
                        group!="unresolved" and group!=row[4]):
                    raise ValueError("Tier and lineage disagree for "+key)
                basis=row[3]
            if header[2:3] == ["call:sensitive"]:
                if (len(calls)!=1 or header[3:5]!=["info:tier","info:candidate"] or
                        header[-2:]!=["info:baseline","info:recovery"]):
                    raise ValueError("Malformed sensitivity profile")
                tier, original, rule = row[3], row[-2], row[-1]
                if tier not in {"corroborated","supported","tentative","unresolved"} or (
                        original != (row[4] if tier in {"corroborated","supported"} else "unresolved")):
                    raise ValueError("Invalid original tier for "+key)
                if rule:
                    from sensitive import recovery
                    if group != row[4] or rule != recovery(dict(zip(header,row))):
                        raise ValueError("Invalid recovery for "+key)
                elif group != original:
                    raise ValueError("Changed original call for "+key)
                basis = "recovered" if rule else tier
            label = role(group, target)
            counts[group] += 1
            status[basis] += 1
            roles[label] += 1
            if target and (target in calls or key in hits):
                origin = ("listed" if key in hits else "unlisted") if target_hits else "not_supplied"
                overlap[origin, label, basis] += 1
                focal.writerow([key,target,hits.get(key,""),group,basis,label]+calls)
            for sample, i in zip(samples, fields["fragments"]):
                value = float(row[i])
                if not math.isfinite(value) or value < 0:
                    raise ValueError(f"Invalid fragment estimate for {key} in {sample}")
                amounts[sample][group] += value
            writer.writerow([key, length, group, basis, label] + row[2:])
    if ids:
        raise ValueError(f"Missing evidence for {len(ids)} transcript(s), including {next(iter(ids))}")
    total = sum(counts.values())
    if target:
        write_tsv(out/"target_support.tsv", ["any_match_table","role","basis","transcripts"],
                  ((*k, v) for k, v in sorted(overlap.items())))
    groups = sorted(counts, key=lambda g: (-counts[g], g))
    write_tsv(out/"lineages.tsv", ["lineage","role","transcripts","percent_transcripts"],
              ((g, role(g, target), counts[g], f"{100*counts[g]/total:.6f}") for g in groups))
    totals = {}
    if samples:
        for s in samples:
            totals[s] = math.fsum(amounts[s].values())
            if not math.isfinite(totals[s]) or totals[s] <= 0:
                raise ValueError(f"Invalid total assigned fragments in {s}")
        write_tsv(out/"samples.tsv", ["sample","lineage","role","estimated_fragments",
                  "all_assigned_estimated_fragments","percent_assigned"],
                  ((s,g,role(g,target),f"{amounts[s][g]:.8f}",f"{totals[s]:.8f}",
                    f"{100*amounts[s][g]/totals[s]:.6f}") for s in samples for g in groups))
    return dict(lineages=dict(counts), basis=dict(status), roles=dict(roles),
                any_match_rows=len(hits) if target_hits else None,
                overlap_rows=sum(n for (origin,label,_),n in overlap.items()
                                 if origin=="listed" and label=="target_candidate") if target_hits else None,
                sources=[header[i][5:] for i in fields["call"]], assigned_fragments=totals,
                target_seen_in_input=target_seen if target else None)


def report(out, summary):
    a, p = summary["assembly"], summary["profile"]
    esc = html.escape
    name = esc(summary["mode"].capitalize())
    if summary["target"]:
        name += " · " + esc(summary["target"])
    lines = ['<!doctype html><html lang="en"><meta charset="utf-8">',
             '<meta name="viewport" content="width=device-width,initial-scale=1">',
             '<title>Transcriptome profile</title><style>body{margin:4% auto;padding:0 4%;max-width:860px;color:#173344;font:16px/1.5 system-ui}h1{margin:8px 0}h2{font-size:20px;margin-top:2em}small{color:#23695e}table{width:100%;border-collapse:collapse}th,td{padding:7px;text-align:right;border-bottom:1px solid #dce5e5}td:first-child,th:first-child{text-align:left}td{overflow-wrap:anywhere}div{height:6px;background:#148371;margin-top:4px}aside{padding:1em;background:#ecf5f4}a{color:#005a77}</style>',
             f'<small>ENVIRONMENTAL RNA-SEQ / {name}</small><h1>Transcriptome profile</h1>',
             f'<p>{a["transcripts"]:,} transcripts · {a["bases"]:,} nt · N50 {a["n50"]:,} nt · {a["shortest"]:,}–{a["longest"]:,} nt</p>']
    if p["sources"]:
        lines += [f'<p>Imported calls from {esc(", ".join(p["sources"]))}. Each transcript contributes once. Agreement between databases does not establish species identity.</p>']
    else:
        lines.append("<p>Sequence inventory only. No lineage evidence supplied.</p>")
    for warning in summary["warnings"]:
        lines.append(f"<aside>{esc(warning)}</aside>")
    if summary["target"]:
        target = esc(summary["target"])
        lines.append(f'<h2>{target}</h2><p><b>{p["roles"].get("target_candidate",0):,}</b> transcripts have a {target} call with no conflicting or mixed call in the supplied columns. A single source can qualify. These candidates have not been validated for taxonomic accuracy.</p>')
        if p["any_match_rows"] is not None:
            lines.append(f'<p>The separate any-match list contains <b>{p["any_match_rows"]:,}</b> transcripts. Of these, {p["overlap_rows"]:,} also meet the comparison rule. The profiles below use the comparison rule only.</p>')
        lines.append('<p><a href="target_support.tsv">Support breakdown</a> · <a href="target_evidence.tsv.gz">Target evidence</a></p>')
    if p["sources"]:
        lines.append('<p>Different named calls give a conflict. A mixed call without a conflict is ambiguous. Both remain unresolved, as do entries without a named call. Only the supplied lineage columns are used. Other annotations and flags remain in the catalog.</p>')
    if p.get("sources")==["sensitive"]:
        lines.append("<aside>These totals include recovered candidates with weaker protein evidence. The original confidence tier is preserved in the catalog. Report these candidates separately.</aside>")
    for title, field in [("Lineage profile","lineages"),("Evidence","basis")]:
        lines.append(f"<h2>{title}</h2><table><tr><th>Category</th><th>Transcripts</th><th>% of all</th></tr>")
        for g,n in sorted(p[field].items(), key=lambda x:(-x[1],x[0])):
            pct=100*n/a["transcripts"]
            lines.append(f'<tr><td>{esc(g)}<div style="width:{pct:.4f}%"></div></td><td>{n:,}</td><td>{pct:.2f}</td></tr>')
        lines.append("</table>")
    if p["assigned_fragments"]:
        lines.append('<h2>Library profiles</h2><p>Percent of assigned estimated fragments per sample. These percentages describe RNA representation and cannot establish organism abundance.</p>')
        with (out/"samples.tsv").open() as src:
            by_sample = defaultdict(dict)
            for r in csv.DictReader(src, delimiter="\t"):
                by_sample[r["sample"]][r["lineage"]] = float(r["percent_assigned"])
        groups = list(next(iter(by_sample.values())))
        lines.append('<section style="overflow:auto"><table><tr><th>Lineage</th>'+''.join(f'<th>{esc(s)}</th>' for s in by_sample)+'</tr>')
        for group in groups:
            lines.append('<tr><td>'+esc(group)+'</td>'+''.join(f'<td style="background:rgba(20,131,113,{min(0.55, v[group]/100):.3f})">{v[group]:.2f}</td>' for v in by_sample.values())+'</tr>')
        lines.append('</table></section><p><a href="samples.tsv">Library table</a></p>')
    lines.append('<p><a href="catalog.tsv.gz">Transcript catalog</a> · <a href="lineages.tsv">Summary</a> · <a href="manifest.json">Run record</a></p></html>')
    (out/"report.html").write_text("\n".join(lines), encoding="utf-8")


def run(fasta, out, mode, evidence=None, target=None, expected=None, target_hits=None):
    if mode not in {"catalog","focal","exploratory"}:
        raise ValueError("Invalid mode")
    if (mode == "focal") != (target is not None):
        raise ValueError("Specify --target only with focal mode, where it is required")
    if target is not None and (not valid_label(target) or target in RESERVED):
        raise ValueError("Invalid target label")
    if target_hits and not target:
        raise ValueError("Only focal mode accepts --target-hits")
    if (mode == "catalog") != (evidence is None):
        raise ValueError("Use catalog mode without evidence. Focal and exploratory modes require --evidence.")
    if out.exists() or out.is_symlink():
        raise ValueError(f"Output already exists: {out}")
    files = {"fasta":fasta}
    if evidence:
        files["evidence"] = evidence
    if target_hits:
        files["target_hits"] = target_hits
    hashes = {k:digest(v) for k,v in files.items()}
    if expected and hashes["fasta"] != expected:
        raise ValueError("Assembly SHA-256 does not match")
    out.parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=".envrna-", dir=out.parent))
    try:
        ids, assembly = inspect_fasta(fasta)
        profile = process(work, ids, evidence, target, target_hits)
        if sum(profile["lineages"].values()) != assembly["transcripts"]:
            raise ValueError("Incomplete catalog")
        if any(digest(f) != hashes[k] for k,f in files.items()):
            raise ValueError("An input changed during the run")
        warnings = []
        if evidence and not expected:
            warnings.append("Reference checked by ID and length only. Supply --fasta-sha256 from the evidence-generating run to verify exact input bytes.")
        if target and not profile["target_seen_in_input"]:
            warnings.append("Target label absent from input calls. Check spelling, group definitions and reference coverage.")
        summary = dict(version=VERSION, code_sha256=digest(Path(__file__)), mode=mode, target=target,
                       sha256=hashes, expected_fasta_sha256=expected, warnings=warnings,
                       assembly=assembly, profile=profile)
        report(work, summary)
        summary["output_sha256"] = {p.name:digest(p) for p in work.iterdir()}
        (work/"manifest.json").write_text(json.dumps(summary, indent=2, sort_keys=True,
                                                   allow_nan=False)+"\n")
        work.rename(out)
        return summary
    finally:
        if work.is_dir():
            shutil.rmtree(work)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--version", action="version", version=VERSION)
    cli.add_argument("--mode", required=True, choices=["catalog","exploratory","focal"])
    cli.add_argument("--fasta", type=Path, required=True)
    cli.add_argument("--evidence", type=Path)
    cli.add_argument("--target", help="Exact focal group label, required for focal mode")
    cli.add_argument("--target-hits", type=Path, help="Optional separate table of any-match support")
    cli.add_argument("--fasta-sha256", help="Expected file digest from upstream records")
    cli.add_argument("--out", type=Path, required=True)
    a = cli.parse_args()
    try:
        result = run(a.fasta, a.out, a.mode, a.evidence, a.target, a.fasta_sha256, a.target_hits)
    except (OSError, csv.Error, ValueError, OverflowError) as e:
        cli.error(str(e))
    print(f'{result["assembly"]["transcripts"]:,} transcripts. Report: {a.out / "report.html"}')


if __name__ == "__main__":
    main()
