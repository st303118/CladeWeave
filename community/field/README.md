# What changes when a class is missing?

[Interactive results](report.html) · [Reproduction guide](REPRODUCE.md) · [Field assignments](scores/natural_ranks.tsv) · [Reference coverage](scores/reference_coverage.tsv) · [DE results](scores/expression.tsv)

Both modes produced the same lineage assignments for every query. Changing the target changed the reporting role, as intended. Agreement with published field annotations depended strongly on the reference panel. **Order-level DE should remain experimental.** Phylum-level results are useful for screening relative RNA abundance where the community and references have been checked. Neither rank identifies regulation within a species from a mixed sample alone.

## Nine plankton libraries

We sampled 13,979 distinct transcripts detected in nine Tara Oceans RNA libraries from stations 100 and 102. The nine libraries contributed 17,723 library–transcript records before we counted shared IDs once. The [MATOU v1.5 catalog](https://www.genoscope.cns.fr/tara/localdata/data/Geneset-v1.5/) provides sequences, taxonomic annotations and sample occurrences. The [study](https://www.nature.com/articles/s41467-025-58027-7) describes the reference searches behind those annotations. This is a comparison with published labels. Both analyses use sequence similarity, and neither establishes a transcript’s source organism independently.

The multi-lineage panel included 1,377,314 proteins and 627,275 coding nucleotide references. It made 1,144 primary calls, left 12,450 transcripts unresolved and placed 193 in recovery and 192 in a separate coding-candidate list. Only primary calls could receive ranks. Of 197 focal stramenopile calls, 103 agreed with the published lineage, 70 disagreed and 24 had no comparable label. The catalog contained 340 labeled stramenopiles in this draw.

| Reporting level | Published labels | Pipeline calls | Agreement among comparable calls | No comparable label |
|---|---:|---:|---:|---:|
| Broad lineage | 9,389 | 1,144 | 733/1,039 | 105 |
| Order | 2,666 | 78 | 13/26 | 52 |
| Class | 8,665 | 200 | 114/161 | 39 |
| Phylum | 2,764 | 452 | 319/326 | 126 |

The 319 matches at phylum cover 11.5% of the 2,764 records with an external phylum. Among 126 other calls lacking a comparable phylum, [80 conflicted with a broader lineage](scores/unscored_conflicts.tsv). Quoting 97.9% agreement alone would hide these cases. The smaller algal panel matched only 101 of 552 comparable broad-lineage calls. The two panels have different taxonomic coverage and different called subsets. See the [sample-level calls](scores/natural_channels.tsv) and the [separate list of conflicts without a matching rank](scores/unscored_conflicts.tsv).

Dinophyceae accounted for 295 of the multi-lineage panel’s 306 broad-lineage disagreements. The reference set included just 46 proteins and no nucleotide records from this class. Across all classes, 220 natural transcripts had an explicit class missing from both reference types, including 181 Polycystinea. Of those 220, seven received primary calls, one entered recovery, one was a coding candidate and 211 remained unresolved. Even a class that is technically represented may have poor coverage.

## Removing two classes

We removed Coscinodiscophyceae and Trebouxiophyceae from both protein and nucleotide panels in the algal benchmark. The expanded panel lost 112,254 paired records. In a direct control, 2,160 coding sequences came from those classes. The classifier made 220 class assignments for them, all wrong. At order, nine of 13 calls were scorable and all nine were wrong. At phylum, 292 of 295 calls agreed with the source, covering just 13.5% of the 2,160 queries. [Control records](scores/control_ranks.tsv) include a separate analysis excluding exact matches.

The initial field draw had no comparable order calls under the algal panel. We therefore drew [8,645 additional transcripts with published orders](evidence/order_labels.tsv), enriched for stramenopiles, from the same catalog. Of these, 5,610 had published assignments to Coscinodiscophyceae. Across the entire additional draw, order agreement was 2/21 with the algal panel and 1/21 after removal. Phylum agreement was 1,594/1,597 and 976/978 respectively. Within the 5,610 centric diatom records, all 696 class calls after withdrawal conflicted with their labels. All 862 phylum calls agreed. The challenge tests failure under reference loss. Its proportions do not estimate taxon frequencies in plankton.

## Order and phylum DE

We reused the two [known-source mixtures](../lineage/README.md) and all 60 simulated libraries. These controls include 5,760 transcripts from 24 source assemblies. Of 1,152 planted changes, 1,056 had a source order and 960 had a source phylum in this taxonomy. No rank was filled in by inference. For focal DE we prespecified Chlamydomonadales at order and Chlorophyta at phylum. Their denominators differ from those of the exploratory screen.

| Mode and rank | Changes with known rank | Correct detections, algal panel | Correct detections, two classes removed | Null calls, before / after |
|---|---:|---:|---:|---:|
| Exploratory order | 1,056 | 446 | 281 | 2 / 2 |
| Exploratory phylum | 960 | 597 | 360 | 1 / 1 |
| Focal order | 288 | 115 | 118 | 1 / 1 |
| Focal phylum | 528 | 304 | 202 | 1 / 2 |

Correct detections required a matching taxon, correct effect direction and DESeq2 BH-adjusted P below 0.05. With the original algal panel, 490 planted changes reached a correctly assigned order test and 662 reached a correctly assigned phylum test. Using true group labels instead gave 951 and 857 correct detections. Failure to assign a usable rank accounts for much of the difference.

In the order screen, 16 of 483 exploratory response calls were assigned to the wrong order and another 21 came from unchanged transcripts. After class removal, these counts were 21 and 13 among 316 calls, with one additional unscorable call. The small increase in correct focal order detections coincided with five wrong-order calls and one unscorable call. Do not select a panel on discovery count. Two null trials cannot establish general false discovery control.

Changing only the relative contribution of individual species produced 1,203 order and 1,572 phylum calls in the original exploratory fits. Doubling two classes produced zero order calls and 269 phylum calls. Composition changes can alter relative abundance within a larger group. The [group tables](scores/expression_by_group.tsv) include DESeq2 and the separate edgeR quasi-likelihood comparison.

These field records contain reported occurrence values without a replicated treatment design for our contrasts. All DE figures here come from controlled data. The natural and controlled tests use separate denominators. Recovery and coding-only candidates never enter inferred DE. The remaining priority is to add and independently test references for poorly covered lineages, particularly dinoflagellates, before interpreting order assignments or running automatic DE on environmental communities.
