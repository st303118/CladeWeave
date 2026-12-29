# Distinguishing close relatives with two reference strains

[Offline figure and model comparison](report.html) · [Reproduce the analysis](REPRODUCE.md) · [Run the classifier](../../CLASSIFY.md)

Testing a second strain increased the number of correct species assignments from 190 to 231 under the same calibration requirements. Neither calibrated method made a wrong assignment in the validation mixture. Only three species qualified, and one of them lost sensitivity. Use the two-panel results for candidate review. Automatic species-specific differential expression remains disabled.

## What changed

We searched two coding sequence panels separately. Six species had a different reference strain in each. Species with only one suitable source kept the same reference in both. In particular, we excluded the organelle-only IMET1 annotation from the second panel. Each genus had at least two competing species.

The [comparison](../../strain_support.py) checks for disagreements, close competitors and markers supporting another species. For a candidate below the original single-strain threshold, it also requires agreement across both strains in nucleotide alignments, exclusive 31-base segments and translated 11-residue segments. Both kinds of markers come from the same reference coding sequences.

The [development mixture](development/scores/species.tsv) exposed a problem. The joint screen made 88 incorrect species calls, all to *Arabidopsis lyrata*. In the control where only missing relatives increased, DESeq2 reported 91 changes among assigned targets, compared with one using known identities. We therefore added a species eligibility check before evaluating the next mixture. We kept the unsuccessful results available for comparison.

We set the [eligibility criteria](holdout_protocol.json) using development data. A species needed 20 or more correct assignments, at least 200 challenges from absent congeners and zero incorrect assignments to that species. We applied the same requirements separately to both approaches. We excluded one identical sequence from calibration after comparing both orientations. The two draws shared no locus IDs or protein accessions. The [eligibility table](validation/calibration.tsv) identifies each reason for withholding a species.

## Validation

Each draw used ten represented species and ten species absent from the species panels. For each source we selected 160 intact coding sequences and 80 fragments. An additional 80 constructed chimeras tested conflicting evidence. Three absent relatives changed in the validation draw, including *Dictyostelium intermedium* and *Skeletonema grevillei*. The remaining 17 query assemblies were shared between draws. This tests new sequences and some new competitors. It does not establish performance across unrelated communities or untranslated regions.

Both focal profiles and the exploratory profile agreed on lineage for all 4,880 entries in each draw. The validation [reference audit](validation/panel.audit.json) found no excluded source species or exact challenge matches in the broad lineage references. The separate species panels used different source samples from the queries and deliberately contained the ten represented species.

Of 4,800 single-source validation sequences, 2,098 received a default lineage and 2,050 were correct (97.71% precision, 42.71% recall). Three chimeras received a lineage and none received a species. **Recovery stayed separate.** Of 277 recovery candidates, 259 had the right lineage. Neither recovery nor the two coding-only candidates contributed to inferred species assignments or their DE fits.

| Species method | Correct | Wrong | Precision | Recall of 2,400 represented |
|---|---:|---:|---:|---:|
| Original strain | 228 | 53 | 81.14% | 9.50% |
| Alternate strain | 203 | 45 | 81.85% | 8.46% |
| Either, excluding conflicting calls | 300 | 71 | 80.86% | 12.50% |
| Joint screen before calibration | 293 | 86 | 77.31% | 12.21% |
| Original strain after calibration | 190 | 0 | 100% observed | 7.92% |
| Joint screen after calibration | 231 | 0 | 100% observed | 9.63% |

The joint screen misassigned 81 *A. arenicola* and five *A. halleri* sequences to *A. lyrata* before calibration. Withholding *A. lyrata* also removed genuine matches. Neither calibrated approach assigned any of the 2,400 missing-relative queries. This small test cannot guarantee the same precision elsewhere.

| Species (240 queries each) | Calibrated first | Calibrated joint | Net |
|---|---:|---:|---:|
| *Arabidopsis thaliana* | 79 | 115 | +36 |
| *Ectocarpus fasciculatus* | 42 | 57 | +15 |
| *Ectocarpus siliculosus* | 69 | 59 | −10 |
| Other seven targets combined | 0 | 0 | 0 |

The joint method retained 169 assignments and gained 62. Of the gains, 51 cleared the original threshold with the alternate reference and 11 required the additional DNA and peptide evidence. Among 21 lost calls, 14 had close competitors or reached the search reporting limit, six had conflicting markers and one had a conflicting species. The [default-change rule](protocol.json) required retaining all previously correct assignments. No target met the separate 50% recall requirement for automatic DE.

[Individual calls](validation/predictions.tsv) · [Counts by species](validation/scores/by_species.tsv) · [Missing relatives](validation/scores/confusion.tsv) · [Lineage counts](validation/scores/lineages.tsv)

## Mixtures with known expression changes

The validation draw used 22,071,338 simulated paired fragments across 54 libraries. Each of three trials included six baseline libraries, six with only absent species increased 2.5-fold, and six with that shift plus changes in 20% of represented transcripts. Each represented species had 12 transcripts at each log₂ fold change of −2, −1, +1 and +2 per trial. Across the three trials this gives 1,440 transcript–trial changes. Each model used the same Salmon quantifications from all 4,800 templates.

| Assignment and model | Testable changes | Detected in right direction and species | Incorrect / total calls | False calls in shift control |
|---|---:|---:|---:|---:|
| Known species, DESeq2 | 1,440 | 1,267 | 62 / 1,329 | 3 |
| Known species, edgeR | 1,440 | 1,250 | 45 / 1,295 | 0 |
| Calibrated first, DESeq2 | 120 | 110 | 8 / 118 | 3 |
| Calibrated first, edgeR | 120 | 104 | 6 / 110 | 0 |
| Calibrated joint, DESeq2 | 141 | 125 | 10 / 135 | 2 |
| Calibrated joint, edgeR | 141 | 121 | 7 / 128 | 0 |

With both strains, DESeq2 detected 88.65% of testable changes and 8.68% of all changes. For edgeR these figures were 85.82% and 8.40%. Only nine of 30 species–trial fits qualified. The other 21 lacked sufficient assignments. A skipped fit provides no evidence about expression. Incorrect calls among the calibrated joint discoveries amounted to 7.41% for DESeq2 and 5.47% for edgeR. These pooled observations across three trials give limited information about expected false discovery rates.

When we omitted calibration, the joint screen produced 100 false DESeq2 calls and 89 false edgeR calls in the shift control. Both assignment errors and normalization within a mixture of species can affect the reported changes. The runs with known identities show that even correct labels leave statistical variation. Using the same templates for simulation and quantification simplifies the mapping problem relative to a field sample.

[All methods](validation/scores/expression.tsv) · [Individual fits](validation/scores/by_fit.tsv) · [Raw and adjusted tests](validation/tests.tsv) · [Simulation truth](validation/effects.tsv)
