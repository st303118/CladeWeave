# Reproduce the reference and expression checks

Work from the software root. Choose a new output directory for each run. The [offline audit](verify.py) uses Python 3.9 or later and the included evidence. It checks memberships, mode agreement, eligible and fitted groups, the two BH adjustments, planted effects and summary counts. It does not rerun the sequence searches.

```sh
python3 -B community/coverage/verify.py
```

## Refit the independent study

The deposited files contain estimated transcript counts. The independent check reuses them. No raw-read remapping is required. Use the R packages listed in [the fit environment](evidence/study/session.tsv), including DESeq2, edgeR and statmod. The last argument sets the thread budget.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B community/coverage/fit_study.py community/coverage/evidence/input refit_study 6
```

This fits 15 combinations of membership, rank and mode. Each directory contains group sizes, reasons for skipped groups, transcript tests and a summary. The reference-bin control fits each group separately. Use within_group_bh for comparison with focal analysis and report_bh for the exploratory comparison. Use the same taxonomic rank in each comparison. Small differences in the last decimal place may arise across R installations.

To repeat the controlled DE check, apply the guarded filter to the earlier class-removal benchmark. The command below extracts only the 5,760 controlled locus IDs, in their original order. The archived input also includes Tara sequences. Use the pinned taxonomy below.

```sh
python3 -B guarded.py --assignments community/field/evidence/omit --taxonomy taxonomy --out masked
awk 'NR==1 || /^l/' masked/assignments.tsv > controlled.tsv
python3 -B community/field/bench.py prepare controlled.tsv control_sets
python3 -B community/field/bench.py fit control_sets community/lineage/evidence/sim refit_controls 6
```

## Build the paired databases

Use [the parent multi-lineage panel](../origin/REPRODUCE.md) and the matching NCBI nodes.dmp and merged.dmp. The archived [panel manifest](evidence/panel.json) gives the taxonomy hashes. Download the complete CDS files for the [13 assemblies](sources.tsv) from NCBI. The group column is a file retrieval convention for CDS-only inputs. The role column separates the nine reference assemblies from the four independent challenges.

```sh
python3 -B community/origin/fetch.py community/coverage/sources.tsv public_inputs
python3 -B community/coverage/build_panel.py --inputs public_inputs --prior parent_panel \
  --taxonomy taxonomy --out expanded_panel --deployment
```

Use expanded_panel in the [paired classifier](../../CLASSIFY.md) for new data. Omit the deployment option to withhold validation taxa. Both variants create paired protein and nucleotide FASTAs. Use the [deployment manifest](evidence/deployment.json) to check the unmasked build. Never score the held-out species against the deployment panel.

## Repeat all six search blocks

Use DIAMOND 2.2.9, minimap2 2.30 and the [two field draws](../field/REPRODUCE.md). Put the four study files in public_inputs using the exact local names and hashes in [downloads.json](downloads.json). The host assembly is also checked against the ReefGenomics MD5. The original server used HTTP, so verify the pinned digest before use. Download the family SOFT record from GEO for the optional sample check.

```sh
python3 -B - <<'PY'
import hashlib, json, pathlib, subprocess
d=pathlib.Path("public_inputs")
for name,record in json.load(open("community/coverage/downloads.json")).items():
    f=d/name
    if not f.exists():
        subprocess.run(["curl","-fsSL","--connect-timeout","10","--max-time","300",record["url"],"-o",str(f)],check=True)
    if hashlib.sha256(f.read_bytes()).hexdigest()!=record["sha256"]:
        raise ValueError(name)
PY
curl -fsSL --max-time 120 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145030/soft/GSE145030_family.soft.gz -o public_inputs/geo.soft.gz
python3 -B community/coverage/count_audit.py public_inputs library_totals.tsv
python3 -B community/coverage/replay.py --inputs public_inputs --prior parent_panel \
  --taxonomy taxonomy --marine marine_draw/field/query.fa --enriched marine_draw/enriched/query.fa \
  --out rerun --threads 15
```

Replay builds the masked panel, checks exact matches, runs the same six partitions in sequence and fits the independent study. On the cluster the partitions and search arms ran in parallel. Each partition was defined by length and ID before the searches. All taxonomic scoring uses the combined assignments. The published search records are in [shards.json](evidence/shards.json). Compare the assignments by transcript ID, then compare group sizes, fold changes and adjusted probabilities. The cluster job receipts and local machine paths are excluded from the software distribution.
