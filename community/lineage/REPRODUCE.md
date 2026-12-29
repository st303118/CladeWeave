# Reproduce the lineage benchmark

Run from the software root. Use a new output directory for each run. No data download or R installation is needed for the offline check.

```sh
python3 -B community/lineage/verify.py
```

This checks the saved files and recounts assignments, eligible transcripts, positive controls, focal agreement, multiple-testing adjustments, response detection and composition summaries. It uses the archived estimates and test records. Only the full replay rebuilds searches and assignments.

## Refit from the supplied counts

The tested environment used R 4.5.3, DESeq2 1.50.2 and edgeR 4.10.7 with statmod on Linux. Put Rscript on PATH. Eight CPUs suffice to run the comparison in batches. Refitting uses the same two count and effective-length matrices for all three ranks and modes.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B community/lineage/replay.py --refit --threads 8 --work lineage_refit
```

Compare lineage_refit/scores with [the published counts](scores/expression.tsv). The [model worker](../../lineage_fit.R) and [assignment and adjustment code](../../lineage_de.py) are the same modules used by the analysis commands. The known-label fits use source taxonomy as a positive control. Their labels must never enter a study fit.

## Replay from public coding sequences

Use Python 3.12, DIAMOND 2.2.9, minimap2 2.30, Salmon 1.10.3, curl and the R environment above. Allow scratch space for the public sequences, two indexes, temporary reads and 60 quantifications. Supply the NCBI taxonomy nodes.dmp and merged.dmp in taxonomy. The [source audit](evidence/source.audit.json) records the node file checksum. An updated taxonomy may change rank paths. The downloader verifies the [50 named public sources](sources.tsv) against their respective provider checksums.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B community/lineage/replay.py --inputs public_cds --taxonomy taxonomy \
  --download --threads 24 --work lineage_run
```

Omit --download for cached CDS files and checksum lists. The full replay uses the archived prior locus lists during sampling, so keep earlier benchmark folders. The [generator](draw.py) draws fresh loci, builds the nested reference panels and removes duplicate sequences within the draw. The [audit](check_inputs.py) checks coordinates, strand, source labels, prior identifiers and exact matches. The simulation uses two independent seeds, negative-binomial counts and six libraries per condition. For each trial, [paired-end simulation](simulate.py) uses 75-base reads with a 0.4% substitution probability. Salmon estimates fragment counts on the full trial mixture. Quantification and search results can vary slightly with tool versions or multithreading.

The [trial design](simulate.R), [comparison driver](compare.py) and [scoring code](evaluate_lineage.py) document the known changes, controls and denominators. The reference and fitting stages ran as separate compute jobs for this release. The replay driver executes those stages in sequence.
