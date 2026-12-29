# Lineage-level differential expression in mixed samples

[Interactive report](report.html) · [Commands for a new study](../../LINEAGE_DE.md) · [Reproduction guide](REPRODUCE.md)

We tested two mixtures with different coding loci and independent simulated expression changes. Broader ranks recovered more of the known changes. They also combined RNA from different organisms. The expression results describe relative transcript abundance in the assigned group. To attribute those changes to gene regulation within an organism requires additional evidence about its abundance.

## Assignment accuracy

We sampled 80 intact coding sequences and 40 partial sequences from each of 24 public assemblies per mixture. The 5,760 queries had distinct sequences, loci and protein accessions. Both mixtures used the same source assemblies with different loci. The references came from 26 other assemblies, including alternate strains and close relatives. No query assembly was its own reference. We excluded loci and protein IDs from the earlier benchmark lists. The [source manifest](sources.tsv) identifies the NCBI assemblies.

| Rank | Correct / assigned | Precision | Recall of 5,760 | Precision excluding exact matches |
|---|---:|---:|---:|---:|
| Genus | 899 / 901 | 99.78% | 15.61% | 99.72% |
| Family | 1,994 / 2,037 | 97.89% | 34.62% | 97.68% |
| Class | 3,752 / 3,752 | 100% | 65.14% | 100% |

The last column excludes 193 exact nucleotide matches to the expanded reference, leaving 5,567 queries. Seven of 16 genera and two of 12 families were absent from the reference panel. The absence of family 33636 accounted for 34 of the 43 family errors. All six classes were represented. The class results therefore cannot establish performance with an absent class.

Both modes agreed on the broad lineage of all queries. The primary profile contained 4,446 transcripts. We kept 183 recovery candidates separate and left 1,131 unresolved. Neither group entered inferred DE fits. The positive control used the true source of every transcript, independent of classification.

[Assignment counts and exclusions](scores/classification.tsv) · [Misassignments](scores/errors.tsv) · [Rank decisions](evidence/assignments.tsv)

## Two independent expression trials

Each trial used six independent simulated libraries per condition, including baseline. The response condition changed 24 transcripts per source, six at each log₂ fold change of −2, −1, +1 and +2. We quantified 12,020,817 simulated paired fragments across 60 libraries against the full template pool for their trial. We analyzed each lineage separately at each rank. The [protocol](protocol.json) specifies the focal taxa and primary comparisons.

### Exploratory mode

We adjusted finite P values across fitted groups at each rank within each trial and comparison. All ranks had the same 1,152 known changes. Testable changes were correctly assigned to their true taxon and had a finite test. Correct detections also required the expected direction.

| Rank | Testable | Correct DESeq2 calls / all calls | Detected among testable | Detected overall | Correct edgeR calls / all calls |
|---|---:|---:|---:|---:|---:|
| Genus | 149 | 129 / 139 | 86.6% | 11.2% | 128 / 135 |
| Family | 392 | 349 / 368 | 89.0% | 30.3% | 344 / 362 |
| Class | 739 | 663 / 700 | 89.7% | 57.6% | 655 / 682 |

The observed incorrect fractions among DESeq2 calls were 7.2%, 5.2% and 5.3%, respectively. The family result included five calls assigned to the wrong taxon. Two trials are insufficient to establish long-run false discovery control. The positive control using known membership detected 1,031, 1,032 and 1,032 changes, respectively. Classification and small groups limited the number that reached testing. Skipped groups give no evidence for or against differential expression.

### Focal mode

Each focal analysis used one prespecified taxon and adjusted within that taxon. The targets differ across ranks. Their denominators refer only to real changes in that target.

| Target | Known changes | Testable | Correct DESeq2 calls / all calls | Correct edgeR calls / all calls |
|---|---:|---:|---:|---:|
| Genus 2879, *Ectocarpus* | 96 | 57 | 48 / 51 | 48 / 50 |
| Family 3065, including *Volvox* and *Gonium* | 144 | 39 | 35 / 36 | 34 / 34 |
| Class 3166, including *Volvox* and *Chlamydomonas* | 288 | 155 | 139 / 148 | 138 / 146 |

Focal and exploratory fits agreed on coefficients, raw P values and within-group adjustments for the same features. Their reported significance can differ because the exploratory adjustment includes additional hypotheses.

## When does composition matter?

| DESeq2 control | Exploratory genus / family / class | Focal genus / family / class |
|---|---:|---:|
| Independent null | 0 / 0 / 1 | 0 / 0 / 2 |
| Two whole classes doubled | 0 / 0 / 0 | 0 / 1 / 0 |
| One species increased in each multi-species genus | 218 / 830 / 1,689 | 94 / 17 / 410 |

In the turnover condition one species per multi-species genus increased 2.5-fold while its relative transcript profile stayed fixed. Even with true labels the analysis called 1,890, 1,953 and 2,141 differences, respectively. These differences can be real at the mixture level. They cannot establish regulation within a species. The raw totals also depend on how many transcripts reached testing at each rank.

A follow-up [composition review](evidence/subgroups.tsv) found that the fraction assigned to family 2878 within class 2870 rose by 9.68 and 11.44 percentage points in the two turnover tests. These summaries show the contribution of more specific assignments, with an explicit remainder for unresolved members. They cannot resolve species turnover within one genus. We used them for interpretation only.

Choose the narrowest defensible rank for the study question before testing. Check the available competitors and composition across libraries. The two draws cover selected algae and simulated coding transcripts. They do not test natural field variability, unknown members of an absent class, or untranslated sequences.

[Complete scores](scores/expression.tsv) · [Trials](scores/by_trial.tsv) · [Individual groups](scores/by_group.tsv)
