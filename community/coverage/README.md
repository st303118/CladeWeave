# Testing the expanded reference panel

[View the report](report.html) · [Reproduce the analysis](REPRODUCE.md) · [Reference accessions](sources.tsv) · [Per-cohort counts](scores/channels.tsv)

The largest gain came from adding dinoflagellate sequences. When the entire symbiont genus was absent, the proportion of its expressed transcripts assigned to the expected broad lineage rose from 1.0% to 66.4%. At class level, only 11.5% qualified. Use the expanded panel for broad profiles and check the share reaching the requested rank before fitting expression models. The optional [guard](../../LINEAGE_DE.md#when-a-close-relative-may-be-missing) helps when false assignments are especially costly. It can discard much of the signal.

## Reference change

We added 270,269 paired coding sequences and translations from nine assemblies. Five dinoflagellates contributed 172,101 pairs, including *Symbiodinium microadriaticum*, *Polarella glacialis*, *Amphidinium carterae*, *Durusdinium trenchii* and *Prorocentrum cordatum*. Two corals and two diatoms broadened the competing evidence. After masking, the starting panel had 46 Dinophyceae proteins and no nucleotide records from that class. The [test panel](evidence/panel.json) has 172,147 proteins and 172,101 coding sequences from Dinophyceae.

The test excluded *Acropora tenuis*, every member of *Cladocopium* and *Effrenium*, and the two additional challenge species *Symbiodinium pilosum* and *S. natans*. A [separate database for future samples](evidence/deployment.json) restores the four reserved dinoflagellate assemblies. It contains 1,761,385 proteins and 1,011,346 coding sequences overall, including 285,949 proteins and 285,903 coding sequences from Dinophyceae. All scores below use the masked databases. The [overlap check](evidence/overlap.json) found no exact whole-query nucleotide match on either strand among 46,537 queries. For the 1,600 known-source coding loci it also compared full translated proteins. One was identical to a reference protein. Excluding it leaves 810 correct broad calls and seven errors among 1,599 queries. The check does not exclude partial sequence matches, homologs or every possible taxonomic synonym.

## Independent study

[Mohamed et al. (2020)](https://doi.org/10.1111/mec.15612) sequenced *A. tenuis* larvae colonized by *Cladocopium goreaui*. We compared colonized samples at 72 and 48 hours, with three libraries per time point, using [GSE145030](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145030) records GSM4304591–GSM4304596. This is a time comparison during development and colonization. The published comparisons with controls address a different question.

Every count ID matched its respective transcript reference, with 25,393 coral rows from [ReefGenomics](http://aten.reefgenomics.org/download/) and 119,820 symbiont rows from [Levin et al., GSE72763](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72763). GEO mentions CPM in its general description and provides separate normalized and estimated count files. We selected the two raw-count matrices. Their [column sums](evidence/library_totals.tsv) range from 17.1–20.3 million for the host and 0.148–0.882 million for the symbiont. We rounded estimated counts and retained 10 or more counts in at least three libraries. Performance applies to these 22,313 eligible transcripts. Neither the source bins nor these sums establish cellular origin or organism abundance. The two matrices were quantified separately. We did not remap reads or test cross-mapping.

| Source | Eligible | Broad matches before | Broad matches after | Other broad calls after | No broad call after |
|---|---:|---:|---:|---:|---:|
| Coral | 18,302 | 2,865 | 10,121 | 0 | 8,181 |
| Dinoflagellate | 4,011 | 42 | 2,665 | 6 | 1,340 |

A broad match here means animals or alveolates. Of the 4,011 symbiont transcripts, 460 reached Dinophyceae and 235 reached order 89954. No host transcript was placed in either focal group. The pinned taxonomy has no explicit symbiont phylum. The phylum comparison therefore covers the coral alone. Of 687 recovery-only records across all six blocks, 218 came from this study. Those 218 candidates and 3,759 coding-only transcripts stayed outside every classifier-derived model. The independent reference-bin comparator uses deposited membership regardless of classifier decisions. It never supplies extra members to a classifier fit.

### Differential expression

We refitted DESeq2 within each assigned group with a condition term, median-ratio normalization, mean dispersion trend, no count replacement and no independent filtering. The published count matrices lack sample-specific effective lengths, so the offset for length was constant. The minimum was 20 eligible transcripts and 10 positive in every library for normalization. Focal tests adjust within the prespecified group. Exploratory tests pool finite probabilities across fitted groups at the same rank. Each method uses BH below 0.05. The two modes gave identical unadjusted results for the common focal tests. Repeated fits at different ranks are sensitivity checks.

| Target | Standard membership | Tested | DESeq2 calls | Calls in source fit | Shared, same direction |
|---|---:|---:|---:|---:|---:|
| Dinoflagellate class | 460 | 460 | 4 | 7 | 4 |
| Symbiont order | 235 | 235 | 2 | 7 | 2 |
| Coral phylum | 6,165 | 6,163 | 43 | 108 | 38 |

The two modes returned the same discovery counts for the targets shown. All three missing symbiont class discoveries fell outside the assigned class. Only 38 of 108 coral source-bin discoveries reached the phylum fit. Those 38 retained significance. Five additional calls arose after refitting and changing the testing family. With the guard, 57 symbiont transcripts reached class and one was significant. The nine order assignments fell below the minimum, so that test was skipped.

**Method sensitivity matters.** The robust edgeR quasi-likelihood analysis shared the fitted offsets and agreed in direction for all four standard focal class calls, both order calls and all 43 phylum calls. None passed its BH cutoff. The small number of replicates, unequal symbiont depth and selection of conserved transcripts limit interpretation. The natural study measures sensitivity to assignment and model choice. True expression changes are unknown. [Study results](scores/study_de.tsv) · [Cross-method checks](scores/methods.tsv) · [Transcript-level tests](evidence/study)

## Additional tests

- With two genera completely absent, 376 of 800 coding loci received correct broad calls, two received wrong calls and 422 received no primary call. The baseline matched four. The guard retained 52 correct broad calls with no errors. When a congener was present, the expanded panel matched 435 of 800, with five errors.
- In the earlier [Tara Oceans draw](../field/README.md), 2,555 of 6,458 published Dinophyceae entries now agreed at the broad level, 38 disagreed and 3,865 remained unresolved. Previously 15 agreed and 295 disagreed. Only 215 agreed at class. In the separate order-enriched sample, 374 of 407 order calls agreed with published labels among 8,645 queries. External catalog labels are proxies. [Rank breakdown](scores/classification.tsv) · [Focal assignments](scores/focal.tsv)
- In the [two-class omission test](scores/missing_classes.tsv), guarding reduced incorrect class assignments among 2,160 withheld loci from 220 to 29. Among 3,600 loci from represented classes, correct class assignments fell from 2,317 to 1,106.
- Reusing [two controlled mixtures](../lineage/README.md), exploratory order tests returned 281 correctly attributed and directed signals and 21 discoveries attributed to the wrong taxon. Guarding retained 107 correct signals and removed all 21 wrong-taxon discoveries. Five guarded order calls involved unchanged transcripts. Guarded phylum fits found 149 correct signals among 153 calls. Both guarded modes reported zero Wald discoveries under the independent null. Species turnover alone yielded 159 exploratory order calls, and scaling a class within a phylum yielded 38 exploratory phylum calls. Those contrasts change the composition of the group without changing within-species regulation. [All controls](scores/known_changes.tsv)

Use broad labels for discovery and treat a finer rank as a separate claim. Never infer regulation within a species solely from the relative composition of a group. Keep recovery candidates available for review even when few primary calls remain.
