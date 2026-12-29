# Reproducing the fine-rank benchmark

Run from the software root with Python 3.9 or later. The packaged results use DIAMOND 2.2.9, minimap2 2.30, R 4.5.3, DESeq2 1.50.2, edgeR 4.10.7 and statmod 1.5.2. See the [R session](evidence/TAIR/session.tsv). Use new destinations.

## Check the saved results

```sh
python3 -B community/fine/verify.py
```

This checks file identities and replays rank decisions from the stored competitor evidence. It checks membership, filters, both multiple-testing corrections and paired raw probabilities. It also regenerates the scored tables and report. The simulation inputs to this offline check are trial counts. The simulation commands below regenerate them from scratch.

## Fit the two studies

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
D=community/fine
python3 -B "$D/fit.py" "$D/evidence/input" TAIR plant_models 8
python3 -B "$D/fit.py" "$D/evidence/input" HS2 algal_models 8
python3 -B "$D/archive_fits.py" plant_models TAIR "$D/evidence/input" plant_check
python3 -B "$D/archive_fits.py" algal_models HS2 "$D/evidence/input" algal_check
python3 -B "$D/fit_diagnostic.py" community/coverage/evidence/input coral_diagnostics
```

The second argument of fit.py identifies the cohort. The last argument is the maximum number of concurrent fits. The study folders include the input counts, design tables, separate eligibility checks and per-feature estimates. Gene and transcript identifiers are linked by SHA-256 to the original source identifiers. Rebuild the draw below to repeat the linkage.

For each study, the two reference extensions, two policies, three ranks and two modes define 24 requests plus one classifier-independent source comparator. Six focal requests had no members. Groups with too few eligible features or too few positive normalizers are identified in groups.tsv. The compact evidence keeps each exploratory table and one copy of each source comparator. The archiver verifies that the corresponding focal raw results match exactly. For focal calls filter to the target taxon and use within_group_bh. For exploratory calls use report_bh. The source comparator is never counted as an assigned group. Simulations, source comparators and diagnostic refits are separate from discovery.

## Repeat the controlled experiments

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
D=community/fine
Rscript --vanilla "$D/calibration.R" lineage_fit.R trials_a 6
Rscript --vanilla "$D/replicate.R" lineage_fit.R trials_b 6
python3 -B "$D/score_trials.py" trials_a first first.tsv
python3 -B "$D/score_trials.py" trials_b repeat repeat.tsv
```

Compare the two tables with [first.tsv](evidence/first.tsv) and [repeat.tsv](evidence/repeat.tsv). The two trials with different dispersion settings share underlying effects and relative library sizes in the repeat. The counts are independent draws. Group IDs identify separate experiments to parallelize model fitting. Each has 600 features and two conditions. Trials with no discoveries contribute zero to the mean false discovery proportion. The null column counts trials with at least one rejection.

## Rebuild the sequence evidence

Use the pinned NCBI taxonomy and the **masked** panel from the [previous benchmark](../coverage/REPRODUCE.md). The program checks its manifest hash. Inputs are the [GEO and TAIR downloads](inputs.json), [HS2 deposit](hs2.py), [six reference assemblies](sources.tsv) and four control assemblies from [the earlier locus benchmark](../lineage/sources.tsv). Download the three files in inputs.json into a directory named downloads using the JSON keys as file names. The remaining downloads and inputs are checked against the provider checksums.

```sh
D=community/fine
python3 -B "$D/hs2.py" --download --inputs downloads --out hs2
python3 -B community/origin/fetch.py "$D/sources.tsv" references
python3 -B - <<'PY'
import csv,sys
from pathlib import Path
sys.path.insert(0,'community/origin')
from fetch import get
with open('community/lineage/sources.tsv') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if row['taxid'] in {'51714','1274662','267566','29204'} and row['assembly'] in {
            'GCA_030268105.1','GCA_964019345.2','GCA_059731425.1','GCA_036939815.2'}:
            get((Path('controls'),dict(row,group='decoy')))
PY
python3 -B "$D/draw.py" downloads hs2 controls taxonomy draw
python3 -B "$D/panel.py" references masked_panel taxonomy challenge
python3 -B "$D/replay.py" --panel challenge --draw draw --taxonomy taxonomy --work validation --threads 12
python3 -B "$D/prepare.py" validation draw hs2 study_input
```

Use study_input in place of community/fine/evidence/input for new fits. The replay processes the same four query partitions serially. The original run used separate allocations. The search tools may vary in output order across machines. Compare sequence IDs, classifications, selected groups and results before interpreting differences in file hashes.

## Build references for new data

Start with the previous [unmasked deployment panel](../coverage/evidence/deployment.json). It already contains *Chlorella sorokiniana*. Add the five remaining sources once. The resulting panel contains benchmark taxa. Restrict it to new samples.

```sh
python3 -B community/fine/extend.py expanded_panel references panels
python3 -B panel_check.py --base panels/base --expanded panels/broad --out panel_validation
```

Compare the [deployment manifest](evidence/deployment/panel.json) and [record counts](evidence/deployment/nested.json). Follow the [classification instructions](../../CLASSIFY.md). Reference sequences and search indexes remain outside the distribution.
