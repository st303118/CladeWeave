# Differential expression within a lineage

This module tests whether a transcript's abundance **relative to other transcripts assigned to its lineage** differs between conditions. It cannot separate changes in organism abundance from gene regulation in the organisms that contributed RNA. Choose a rank and comparison before inspecting the discoveries. Use one rank per analysis. A transcript may appear at several ranks.

The supported design has one condition factor and at least three independent samples per condition. The first condition in the sample sheet is the baseline. The software compares each remaining condition with that baseline. For paired, repeated-measures, confounded or multifactor experiments, use a design that represents those variables.

## Assign taxonomic ranks

Start with the [paired classification](CLASSIFY.md) of the complete assembly. Keep both search folders including their nucleotide alignments, the profile folder, and the same taxonomy dump. The classifier's focal label describes a broad group. Here a focal analysis selects a taxon ID at one rank.

```sh
python3 lineage_de.py assign --classification classification \
  --taxonomy taxonomy --out ranks
```

If the classification used a custom reporting map, supply the same --groups file. Use the full original classification directory. A summary exported from an earlier run lacks the competing alignments. The assignments.tsv file retains all IDs, available ranks, reasons for abstaining and a separate recovery_only field. Blank ranks cannot enter a fit. Look up the desired taxon ID in the same NCBI taxonomy release.

Only primary calls qualify. All near-best protein matches and the competitive nucleotide hits in both panels must share the requested ancestor. A strong competing local alignment can also veto an assignment. A missing rank, conflicting lineage, compartment warning or saturated nucleotide search prevents assignment. The expanded panel must have a qualifying match in at least one evidence channel. DNA alignments need ≥180 aligned bases and ≥70% query coverage. Protein alignments need ≥70 residues, ≥65% query coverage and E ≤ 10⁻¹⁵.

| Rank | Minimum DNA identity | Minimum protein identity |
|---|---:|---:|
| Genus | 96% | 95% |
| Family | 88% | 82% |
| Order | 84% | 72% |
| Class | 80% | 60% |
| Phylum | 80% | 55% |

The [controlled mixtures](community/lineage/README.md) test genus, family and class. The [field and higher-rank tests](community/field/README.md) show why agreement among reference hits alone is insufficient. Order is experimental. Use phylum for exploratory comparisons only after checking expected lineages, close competitors and missing class coverage. Even broad assignments can be wrong when entire groups are absent or poorly represented. Do not resolve an ambiguous transcript by assigning the nearest available order.

## Supply the full expression matrices

The [worked example](examples/check_modes.py) shows how to index a preassembled FASTA, quantify each library and import the estimates. Its Salmon library type `ISR` is specific to the artificial paired reads. Use the library type appropriate for your protocol. If you ran the complete paired-read workflow, it already produced matrices and fitted models.

Quantify each library against the same full transcriptome used for classification. Preserve all modeled transcripts, including those with no assignment. Use unique sample IDs in a two-column, tab-delimited samples.tsv with the header `sample` and `condition`. For example, use six separate rows for control samples C1–C3 and exposed samples E1–E3, with the controls first. Supply one Salmon quant.sf at quant/SAMPLE/quant.sf.

```sh
python3 lineage_de.py matrices --samples samples.tsv --quant quant --out matrices
```

Alternatively supply matching NumReads.tsv and EffectiveLength.tsv with the first column named id and one named column per sample. These must contain estimated fragment counts and positive effective lengths. TPM is unsuitable. Match the exact transcript IDs. The importer checks IDs and lengths across samples. Verify the original index against your assembly independently.

## Fit one prespecified target or explore the sample

Install R with DESeq2, edgeR and statmod. Keep the same files for both modes. The first example uses *Ectocarpus* (taxon 2879). Substitute the desired ID and rank.

```sh
python3 lineage_de.py fit --mode focal --rank genus --taxid 2879 \
  --assignments ranks --samples samples.tsv --counts matrices/NumReads.tsv \
  --lengths matrices/EffectiveLength.tsv --workers 1 --out focal_de

python3 lineage_de.py fit --mode exploratory --rank class \
  --assignments ranks --samples samples.tsv --counts matrices/NumReads.tsv \
  --lengths matrices/EffectiveLength.tsv --workers 4 --out class_de
```

Each lineage has its own normalized counts and dispersion estimates. The [R model](lineage_fit.R) rounds estimated counts and retains transcripts with ≥10 fragments in at least as many samples as the smallest condition. It skips groups with fewer than 20 eligible transcripts or fewer than 10 eligible transcripts positive across all samples. This minimum supports estimation. It does not guarantee adequate power. The DESeq2 Wald model uses a mean dispersion fit, effective-length normalization and median-ratio scaling. Automatic count replacement and independent filtering are disabled. The robust edgeR quasi-likelihood check uses the same offsets up to a constant.

Read fit/groups.tsv for skipped lineages, summary.tsv for counts, and de.tsv for individual estimates and tests. A positive log₂ fold change means higher relative expression in the comparison condition. The report uses finite P values and Benjamini–Hochberg adjustment separately by model and contrast. Focal mode adjusts within its single target. Exploratory mode pools tests across all fitted lineages at the chosen rank. Use report_bh for the decision at <0.05. The within_group_bh column is for comparison. An NA is an unavailable test. The two methods analyze the same samples. For new analyses, we provisionally recommend robust edgeR quasi-likelihood as the primary test. The mean-dispersion DESeq2 Wald model had more false discoveries in the [controlled tests](community/fine/README.md#calibration-under-known-changes). The choice applies to this implementation. Keep any prespecified primary test when reproducing an existing study.

## Report the results

Choose the method before opening the results. This command keeps both estimates and the original multiple-testing adjustment, including the pooled adjustment in exploratory mode.

```sh
python3 report_de.py --fit focal_de --primary QL --out focal_report
python3 report_de.py --fit class_de --primary QL --out class_report
```

The summary reports both call counts and their overlap. The paired table retains every tested feature. A missing P value is flagged as unavailable. The skipped table gives the reason a group was ineligible. For an earlier Wald-primary protocol use --primary Wald.

To investigate a disagreement in a two-condition analysis, rerun the models for one fitted taxon. The audit checks the original inputs and requires both sets of raw P values, estimated fold changes and within-group adjustments to reproduce.

```sh
python3 model_review.py --fit focal_de --samples samples.tsv --counts matrices/NumReads.tsv --lengths matrices/EffectiveLength.tsv --taxid 2879 --out diagnostic
```

The diagnostic comparison includes features significant by either method within that group. Use the original reported BH values for exploratory inference. The [audit guide](community/fine/README.md#why-the-methods-differ) explains the intermediate tests.

## Compare fine-rank assignments

This optional rule uses the original primary evidence. The search commands, software and query set must match, and the larger panel must retain every reference record from the first. Keep the standard assignments for comparison.

```sh
python3 panel_check.py --base panels/base --expanded panels/broad --out extension
python3 rank_evidence.py --classification classification --assignments ranks --taxonomy taxonomy --out competitors
python3 fine_rank.py --classification classification --assignments ranks --split competitors --taxonomy taxonomy --certificate extension/nested.json --out fine_ranks
```

Use fine_ranks as the assignments directory in the fit command to test these memberships. Inspect decisions.tsv alongside the full assignments. A protein from the smaller panel may yield to a better match when its bit score is below 75% of the expanded score and the new match spans at least 110 amino acids, covers at least 75% of the query and reaches 70% identity. All nucleotide competitors remain. Multiple genera can support a shared family. Genus calls require nucleotide evidence. See [the thresholds](fine_rank.py) for all ranks.

Keep this as a comparison until the proposed taxon and rank have passed a held-out challenge. The [known-source results](community/fine/scores/ranks.tsv) include an example of 47 wrong order calls from a single diatom. Missing relatives can create convincing false matches even in a large panel. Never merge recovery or coding-only candidates with the fitted groups.

## Inspect composition

```sh
python3 lineage_review.py --fit class_de --assignments ranks \
  --samples samples.tsv --counts matrices/NumReads.tsv --out class_review
```

For each assigned group the review reports finer groups' shares of estimated fragments before count filtering. It retains the unknown fraction. Changes are differences in condition medians in percentage points. Family profiles use genera, class profiles use families. Genus profiles flag species turnover as unassessed. These summaries may reflect composition, mapping, or expression. Small changes do not exclude turnover within unresolved groups. Neither the fit nor this review promotes recovery candidates.

## When a close relative may be missing

Use the optional guarded analysis when the nearest available sequence could belong to another genus or order. Choose the policy before examining DE. It can reduce false assignments at a substantial cost in sensitivity. See the [reference omission tests](community/coverage/README.md).

```sh
python3 -B guarded.py --assignments ranks --taxonomy taxonomy --out guarded_ranks
python3 -B guard_profile.py --assignments guarded_ranks --target alveolates --out guarded_profile
```

The profile command defaults to both modes. Use --mode exploratory without a target for unknown mixtures. Use --mode focal with a broad target to see only the target-oriented summary. For DE, substitute guarded_ranks for ranks in the fit command. Reuse the full matrices. Each ID appears once in assignments.tsv. The original lineage and ranks are in decisions.tsv. The separate recovery_only.tsv lists review candidates. They remain unresolved in the primary summaries and cannot enter either fit.

The guard uses the existing alignment length, coverage, saturation, compartment and conflict filters. It can only withhold a label. The following minimum identities are percentages. Either molecule can qualify except at genus, where DNA is required. Distinct genera count once across the two searches. Multiple accessions from one genus give no extra credit.

| Rank | DNA / protein with fewer than two named genera | DNA / protein with two or more |
|---|---:|---:|
| Broad lineage | 85 / 70 | 85 / 55 |
| Phylum | 90 / 85 | 85 / 70 |
| Class | 93 / 90 | 88 / 78 |
| Order | 96 / 95 | 93 / 90 |
| Family | 97 / 97 | 96 / 95 |
| Genus | 99 / unavailable | unavailable |

All competitors must support the same broad lineage. Each rank requires agreement at that rank and support for all broader ranks present in the tree. If none of the competing records has an explicit phylum, for example, the phylum stays blank and the class can still qualify. A conflict or a missing rank in only some competitors blocks narrower calls. These are heuristic filters. A highly conserved sequence can still match the wrong lineage when the true lineage has no representation.
