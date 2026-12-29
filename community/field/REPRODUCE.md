# Reproduce the field and higher-rank checks

Run from the software root. Use a new working directory for each experimental run. The evidence files are small tables of assignments, taxonomy, provenance and fitted tests. They contain no raw reads. The code uses the original classification and DE modules. No thresholds were retuned on the field data.

## Check the published records offline

```sh
python3 -B community/field/verify.py
```

This checks the recorded file identities and reconstructs every score table and the HTML report. It verifies query membership, exposure to omitted classes, independent single-mode checks, rank and channel counts, counts used for eligibility, test coverage, BH adjustments, effect direction and the exclusion of recovery from inferred DE. It does not fit a new model or reproduce sequence alignments.

## Refit the two higher ranks

Use Python 3.12, R 4.5.3, DESeq2 1.50.2 and edgeR 4.10.7 with statmod, or compare against these versions if results differ. Run the commands below on a compute node. The fits use the [complete count and effective-length matrices](../lineage/evidence/sim/) for each trial, including unclassified transcripts. Membership is applied after quantification.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B community/field/refit.py --work field_refit --threads 8
```

The two panels share the same counts, independently fitted known-origin controls and sample design. The original jobs used 24 CPUs each. The refit compares group membership, significance, fold changes, raw probabilities and adjusted values to the saved tables. The [original benchmark](../lineage/REPRODUCE.md) documents how to regenerate its reads and Salmon estimates.

## Regenerate the natural samples

Use curl and the NCBI taxonomy files nodes.dmp and merged.dmp matching [the recorded checksums](evidence/sample.json). This downloads bounded ranges of the [MATOU v1.5 files](https://www.genoscope.cns.fr/tara/localdata/data/Geneset-v1.5/), about 548 MiB. Each range is verified against [downloads.json](downloads.json). Omit the download flag for a populated cache.

```sh
python3 -B community/field/replay_field.py --inputs marine_cache --download \
  --taxonomy taxonomy --work marine_draw
```

[Sampling](field_data.py) uses positive entries in the metatranscriptomic occurrence file. Catalog IDs 5,001 through 140,000 exclude the earlier Tara demonstration. We kept only complete records, used upper-case bases and retained ambiguous bases. Within each of nine named samples we selected up to 3,000 IDs by SHA-256 ordering with a fixed prefix. We combined duplicate IDs across libraries before classification and kept their individual sample memberships. This selection describes a fixed catalog segment. It cannot estimate community composition across the ocean. Occurrence values are not fragment counts.

The [additional sample](order_challenge.py) uses the same ID interval after excluding the first draw. It includes all 6,645 remaining stramenopile IDs with published orders, plus 1,000 each from animals and alveolates chosen by hash. Its purpose is to test order assignments on material with a comparable external label. It was added after finding sparse order overlap. Keep it separate from the nine-library draw. The external labels in both samples come from the same catalog and are not ground truth.

## Repeat the searches

Use DIAMOND 2.2.9 and minimap2 2.30. Rebuild or retain the algal panel and blind controls from [lineage](../lineage/REPRODUCE.md) and the multi-lineage panel from [origin](../origin/REPRODUCE.md). Adjust the three input paths as needed. Reuse the downloaded ranges.

```sh
python3 -B community/field/replay_field.py --inputs marine_cache \
  --taxonomy taxonomy --work marine_search --threads 24 \
  --algal lineage_run/panel --blind lineage_run/blind --community ../origin_run/panel
```

The field jobs used separate compute allocations. The replay runs the same searches in sequence and compares assignment files. Reference hashes, software versions and taxonomic mappings matter. The class-removal job mixes known controls and environmental queries in one FASTA. Records are matched to their own evidence by ID and scored in separate tables. The code removes all members of both held-out classes from both molecule types and verifies the remaining reference pairs. The broader community comparison reuses the unmodified multi-lineage panel. It tests field agreement only.

## Read the tables

- Panel keys `ocean` and `omit` denote the complete algal panel and its two-class removal. `diverse` denotes the separate multi-lineage panel. `intact` and `minus` are the same algal comparisons on the order-enriched draw.
- For each rank, `reference` counts transcripts with a usable external or source label. `comparable` counts those with both labels. `fraction_agree` divides agreements by comparable calls. `fraction_retrieved` divides by all labeled records. No-label calls remain in the call total. Broad lineage is the reporting group defined in [the taxonomy map](../../lineages.tsv).
- A missing class means that no reference record has that explicit class ancestor. A query with no class label is counted separately. A reference with no explicit class does not establish coverage. Field labels may be incomplete, obsolete, or wrong.
- The [DE table](scores/expression.tsv) counts tests across two trials. BH adjustment is separate per trial, rank, comparison and method. `testable` counts planted changes in their correct group with finite tests. `correct` also requires the correct effect direction and significance. The response calls split into correct, wrong taxon, unscorable rank, unchanged and wrong sign. For other controls, `other_control` counts assigned calls that agree with the source rank. A zero under `correct` for a control means there was no transcript-specific response to score. The known-origin fits are identical across panel summaries and should be counted once.
- In [the detailed table](scores/expression_by_group.tsv), each `all` row summarizes a trial. The other rows break that total down by fitted taxon. Avoid adding these rows twice. Known-origin controls use the true rank independently of the inference channels. Recovery-only sequences never enter an inferred fit.
