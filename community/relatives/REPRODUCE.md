# Reproduce the close-relative benchmark

From the software root, run the offline check with Python 3.9 or later.

```sh
python3 -B community/relatives/verify.py
```

The verifier checks file identities, recounts the assignments and the eligible transcripts, recalculates the multiple-testing adjustments, and compares every output table with the distributed copy. It uses only the standard library. [Source assemblies](sources.tsv), the [extra reference](extra.tsv), [decision criteria](protocol.json) and [R environment](audit/versions.md) document the inputs. The audit folder contains public identifiers and simulated data. It contains no study reads.

To reproduce the searches and model fits, follow the [previous panel build](../origin/REPRODUCE.md) through the origin panel step. Retain its panel.json, broad.faa and broad.fna and the same NCBI nodes.dmp and merged.dmp. Use the pinned software versions, including minimap2 2.30, DIAMOND 2.2.9, Salmon 1.10.3, R 4.5.3, DESeq2 1.50.2 and edgeR 4.10.7. Put the executables on PATH. Use a fresh work directory on a compute node with space for the references, searches, simulated reads and 54 quantifications. The full driver runs the stages in sequence. The validation run used separate jobs and generated the query draw with Python 3.9, with Python 3.12 for read simulation. Use audit/public.json to verify the query hashes. Different software versions, thread schedules and database revisions can change outputs.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B community/relatives/replay.py --previous origin_panel --taxonomy taxonomy \
  --work relatives_run --inputs public_inputs --download --threads 24
```

The downloader uses the NCBI assembly URLs and checksums. Without --download, provide the files in advance. The additional unannotated genome belongs at public_inputs/GCA_030544225.1/genomic.fna.gz. The two initial panels are immutable. The [source audit](sources_check.py) verifies query sequences, strands and coordinates against the input files. The [reference audit](audit_panel.py) checks the original prefix and the expanded panel independently of the masking code. The [species screen](../../specificity.py) receives no source labels or expression values. The expression test uses [generated effects](design.R), [paired reads](fragments.py), [models](fit.R) and [truth-based scoring](score_relatives.py).

To refit only the statistical models, run from the software root. This creates a new directory and leaves the saved tables unchanged.

```sh
D="$PWD/community/relatives"
mkdir refit && cd refit
Rscript --vanilla "$D/fit.R" "$D/audit/labels.tsv" "$D/audit" 4
python3 -B "$D/score_relatives.py" "$D/audit" "$D/audit" . rechecked
```

In [by_fit.tsv](results/by_fit.tsv), fit = 0 means insufficient features. In [expression.tsv](results/expression.tsv), available counts represented species by trial and fit counts models that could be fitted. The two withdrawal masks exclude the removed species from the planted denominator. Wrong-species calls, false positives on unchanged transcripts and wrong directions are separate columns. The additional genome test reports assignments only.
