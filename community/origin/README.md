# What the classifier can support

[Run the pipeline](../../CLASSIFY.md) · [Reproduce these tests](REPRODUCE.md) · [View the results](report.html) · [Downloadable tables](results/) · [Test criteria](protocol.json)

Use both modes for broad lineage profiling. The current data do not support automatic species selection for differential expression (DE). A change in the abundance of a close relative can appear to be a response in an unchanged host. Keep the complete assembly in the quantification index and inspect the lineage assignments before subsetting the counts.

## Lineage assignment

The test used 10,180 sequences from [17 public eukaryotes](sources.tsv). The focal and exploratory views agreed on lineage for each sequence. Repeating the profiles separately with either Rhodophyta or stramenopiles as target gave the same calls as the target-free profile. The table covers 7,000 fragments from three mixtures. The remaining sequences were matched region controls or templates for a separate expression experiment.

| Profile | Correct | Incorrect | Precision | Recall |
|---|---:|---:|---:|---:|
| Baseline | 2,565 | 58 | 97.79% | 41.33% |
| Expanded references, default | 3,478 | 40 | 98.86% | 56.04% |
| Expanded with coding additions | 3,502 | 42 | 98.81% | 56.43% |
| Coding additions alone | 24 | 2 | 92.31% | 0.39% |
| Recovery alone | 98 | 10 | 90.74% | 1.58% |

Precision counts wrong assignments among all calls, including calls on the 794 fragments from outside the group map. The recall denominator is the 6,206 fragments whose source group the classifier can name. The default left 3,482 of 7,000 unresolved. Of 40 errors, 34 involved the two sources outside the map. Eight added reference sources improved both precision and recall on the same queries. The benchmark's experimental primary profile included coding additions. Their lower precision led us to separate them in the software's default report. Recovery stays separate in every comparison.

The default recovered 778 of 1,000 Rhodophyta fragments in the common mixture and 27 of 30 in the rare mixture. It made no false Rhodophyta calls in those mixtures or in the 2,000-fragment target-absent mixture. One separate full-mRNA control from *Sphaeroforma arctica* was incorrectly assigned to Rhodophyta. The two red algae in this test are an insufficient basis for generalizing to other red-algal taxa.

On 495 loci with matched controls, coding coverage increased correct full-mRNA assignments from 175 to 210, with two additional errors. Only 11 of 293 UTR-only fragments in the mixtures received a correct lineage. Most untranslated fragments will remain unresolved.

[Results by group, species and region](results/metrics.tsv) · [Focal calls](results/focal.tsv) · [All predictions](results/predictions.tsv) · [Recovery](results/recovery_only.tsv) · [Mode checks](results/mode_check.json)

## Species assignments

The lineage searches excluded the source species. A separate nucleotide comparison used a different reference strain of each of four species, including a congeneric competitor. Each species missed the 50% recall screen. The lowest precision occurred when another member of the same genus lacked a reference.

| Candidate | Correct / called | Recall |
|---|---:|---:|
| *Skeletonema costatum* | 146 / 146 | 36.7% |
| *Skeletonema dohrnii* | 136 / 193 | 34.2% |
| *Ectocarpus crouaniorum* | 22 / 23 | 5.5% |
| *Ectocarpus siliculosus* | 19 / 20 | 4.8% |

In a follow-up using the same 7,000 fragments, we tripled the amount of *S. marinoi* and kept *S. dohrnii* unchanged. The *S. dohrnii* candidate list contained 57 *S. marinoi* sequences. DESeq2 called all 57 and another 29 genuine *S. dohrnii* sequences, 28 of which appeared to decrease. Testing the 398 known *S. dohrnii* fragments produced zero calls. The counts are consistent with a shift in the normalization baseline when the wrong species enters the subset. Substituting edgeR left 77 apparent changes, including all 57 incorrectly assigned sequences.

[Species results and exact-match sensitivity](results/species.tsv) · [Fragment stress test](results/stress.tsv) · [Matched statistical comparison](results/model_stress.tsv)

## Known changes and read allocation

The 96-library benchmark combined a change in the relative abundance of a diatom with known twofold and fourfold effects. Four trials used different transcripts for the planted changes. The denominators below count transcript–trial combinations. Both methods of specifying a target, lineage for the red algae and species for the diatom, used the same competitive quantifications. Neither classified target set contained a coding addition or a recovery candidate.

| Complete index, DESeq2 | Planted | Retained | Detected | Other calls | Detection among all planted |
|---|---:|---:|---:|---:|---:|
| Red-algal lineage | 192 | 154 | 143 | 13 | 74.5% |
| *S. costatum* | 288 | 122 | 116 | 7 | 40.3% |

The tests detected 92.9% and 95.1% of the retained effects. With known membership, detection reached 181 of 192 and 272 of 288. Most missed effects occurred during assignment. In a separate contrast where only *S. dohrnii* abundance changed, no classified *S. costatum* features were significant with the complete index. Omitting 120 competing sequences from the index produced 121 false calls across the four trials on the same reads.

An additional 18 libraries used the fragmented mixture. In that experiment, 140 of 204 planted red-algal changes were detected, with six other calls. The 114 libraries in these tests are simulations. They do not establish the power or accuracy of a study on environmental RNA.

[Quantification](results/quantification.tsv) · [Expression comparisons](results/expression.tsv) · [Trials](results/trials.tsv) · [Checks](results/checks.json)

## Statistical calibration

The initial DESeq2 count simulations produced at least one false discovery in 20 of 100 red-algal and 14 of 100 diatom null contrasts. We repeated the test with fresh counts and compared DESeq2 Wald tests with edgeR quasi-likelihood tests. Both models used the same transcripts and matched offsets. Under the complete null, the fraction of trials with any significant call estimates the false discovery rate. Under a mixture of null and changed transcripts, we report the mean fraction of calls that were false across trials.

| Matched trials | Red-algal null | Diatom null | Red-algal mean false fraction with effects | Diatom mean false fraction with effects |
|---|---:|---:|---:|---:|
| DESeq2 Wald | 13/100 | 10/100 | 5.94% | 5.36% |
| edgeR quasi-likelihood | 8/100 | 4/100 | 4.03% | 3.87% |

The quasi-likelihood test warrants further evaluation for lineage-level DE. The red-algal null estimate has a Monte Carlo standard error of about 2.7 percentage points. These tests cannot establish a universal 5% error rate. They used independent counts, a flat dispersion trend, six libraries per condition and fixed taxonomic masks. The missing-species experiment shows why a statistical model alone cannot address incorrect membership.

[Initial calibration](results/calibration_summary.tsv) · [Independent comparison](results/model_check.tsv) · [Readiness decision](results/decision.json)

Before enabling automatic host DE, validate close-relative exclusions on independent source panels, including target-absent mixtures. Keep unresolved transcripts in the mapping reference and quantify against all plausible competitors. The present release supports a preassembled transcriptome as input. It does not yet automate assembly from reads or genome-guided analysis.
