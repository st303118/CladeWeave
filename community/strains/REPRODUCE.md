# Reproduce the strain comparison

Run from the software root. The offline check needs Python 3.9 or later. It checks file identities, rebuilds the eligibility table and both strain decisions from the stored markers, checks the profile records, and recalculates the DE summaries and Benjamini–Hochberg adjustments.

```sh
python3 -B community/strains/verify.py
```

The [development](sources.tsv) and [validation](heldout.tsv) manifests include public assembly IDs, source samples, strains and NCBI locations. The package contains simulated data and derived test results. The full replay also needs the public reference files.

## Refit the models from the supplied matrices

The test environment used R 4.5.3, DESeq2 1.50.2 and edgeR 4.10.7 on Linux. Use a new directory. Four workers are shown.

```sh
D="$PWD/community/strains"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir refit_strains && cd refit_strains
Rscript --vanilla "$D/fit.R" "$D/validation/labels.tsv" "$D/validation" 4
python3 -B "$D/score_strains.py" "$D/validation" "$D/validation" "$PWD" "$PWD/results"
```

Compare results with [the archived scores](validation/scores/expression.tsv). The [model](fit.R) rounds Salmon estimates, requires ≥10 fragments in ≥6 of the 18 libraries in a trial and skips fits with fewer than 20 eligible transcripts. Each species, trial and assignment method has its own condition model and effective-length normalization. The DESeq2 Wald and robust edgeR quasi-likelihood tests share offsets up to a constant. We adjust finite P values for each model and contrast separately and use adjusted P < 0.05. The results file includes fitted features regardless of significance.

## Rebuild the mixtures

Use the [origin panel instructions](../origin/REPRODUCE.md) through the reference build. Retain panel.json, broad.faa and broad.fna together with the same NCBI nodes.dmp and merged.dmp. Supply the directory holding the three panel files as origin_panel below. The command rebuilds the intermediate relatives panel before making the strain mixtures. If the matching [relatives panel](../relatives/audit/panel.json) is already available, omit --from-origin and point --previous directly to that directory.

Use a compute node with Python 3.12, curl, DIAMOND 2.2.9, minimap2 2.30, Salmon 1.10.3 and the R environment above on PATH. Allow space for the reference files, searches and 108 quantifications. The replay runs stages in sequence. It requires a new work directory. Omit --download if the NCBI assembly directories and their checksums are already present in public_inputs.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B community/strains/replay.py --from-origin --previous origin_panel \
  --taxonomy taxonomy --inputs public_inputs --work strain_runs --download --threads 24
```

The [query generator](data.py) excludes prior accessions and loci using the distributed benchmark records. [Source checks](sources_check.py) verify the extracted segments against the public records. The [panel audit](audit_panel.py) checks for excluded species, peptides and both DNA orientations. The two [species panels](panels.py) stay separate from the masked lineage databases. The [mode check](modes.py) compares exploratory and focal output on identical evidence.

[Effects](design_holdout.R) use a new negative-binomial draw for each trial. [Read simulation](strain_reads.py) produces unstranded 75-base paired reads with a 0.4% substitution probability and fragment lengths of 155–195 bases. Salmon uses the full mixture with duplicate retention and validated mappings. The replay writes development/results and heldout/results under strain_runs. Compare tables and identities before interpreting differences. Taxonomic releases, sequence revisions, software versions and multithreaded quantification can affect exact reproduction. The benchmark uses known identities for calibration and scoring. Never supply the ground-truth column to an analysis of unknown samples.
