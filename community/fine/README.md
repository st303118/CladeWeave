# Fine-rank assignment and expression tests

[Open the validation report](report.html) · [Reproduce the runs](REPRODUCE.md) · [Study design](protocol.json) · [New RNA-seq analyses](../../LINEAGE_DE.md)

## Where the revised rule helped

We used the same 17,872 nucleotide queries in all searches. Both panels excluded both study species and four controls. The far panel also excluded the genera *Arabidopsis* and *Chlorella*. The near panel included other members of those genera. Neither contained an exact full-length query DNA match on either strand. The two studies had separate count matrices and separate models.

| Source | Reference context | Rank | Standard matches / conflicts | Revised matches / conflicts |
|---|---|---|---:|---:|
| *Arabidopsis thaliana*, 7,666 loci | Near | Family | 4,823 / 0 | 5,154 / 0 |
| *A. thaliana* | Far | Family | 4,171 / 0 | 4,807 / 0 |
| *A. thaliana* | Near | Genus | 2 / 10 | 85 / 0 |
| *A. thaliana* | Far | Genus | 0 / 11 | 0 / 5 |
| *Chlorella* HS2, 8,606 sequences | Near | Family | 1 / 24 | 24 / 23 |
| Four controls, 1,600 loci | Near | Family | 122 / 19 | 80 / 10 |

The balance consists of abstentions. In the near plant family test, 422 loci gained the expected assignment and 91 lost it. The five far-panel genus errors were new calls to *Capsella*. Among controls all 47 revised *Cyclotella cryptica* order assignments and all nine family assignments disagreed with the source. Eight of those order errors occurred on previous abstentions. The taxonomy had no order for the 400 *Coccomyxa viridis* controls. The order denominator is 1,200. The control set comprises 1,600 new loci from previously used assemblies, with 1,599 distinct DNA sequences.

Keep the rule optional. A family result for one plant does not support unattended genus or species identification in a mixed community. A nominally close reference may still be misleading. Inspect [errors by source](scores/ranks.tsv) and [paired gains and losses](scores/changes.tsv) before selecting a lineage.

## What was tested

- [GSE297489](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297489) contributed eight day-six ethanol and eight water samples before freezing. Of 27,416 loci, 12,188 failed the count filter, 7,542 lacked a unique nuclear CDS match and 20 failed the completeness check. Matching gene counts to TAIR10.1 coding sequences tests known coding loci. This is an easier problem than a fragmented de novo transcriptome.
- [GSE146789](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146789) contributed three marine and three freshwater HS2 libraries at day four. Of 57,640 genes, 16,281 passed the count threshold and 8,606 had one matching assembled isoform. RSEM estimates were rounded for modeling. HS2 is the reported source of the culture. Other matches could reflect co-extracted RNA, conserved sequence or database coverage. Sequence origin is unverified.
- The four control species were *Volvox africanus*, *Coccomyxa viridis*, *Skeletonema dohrnii* and *Cyclotella cryptica*. Neither the controls nor the prior [coral benchmark](../coverage/README.md) supplied counts for the new study fits.

Focal and exploratory classification agreed with the combined run on all three panels, including when the focal target changed to stramenopiles. The near challenge contained 171 recovery-only and 52 coding candidates. These never entered classifier DE. The separate whole-cohort comparators ignore all taxonomic assignments. They measure subset sensitivity only.

Both studies used deposited gene counts. We supplied constant unit lengths because sample-specific effective lengths were unavailable. We did not rerun mapping, quantification or assembly. The analysis does not validate those upstream steps. Each study has at most one fitted group per rank in each run. The earlier [controlled mixtures](../lineage/README.md) exercise pooling across multiple groups.

## Why the methods differ

The counts and normalization offsets are shared. The DESeq2 Wald test uses a fitted log fold change and standard error. The [edgeR quasi-likelihood test](https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf#page=94) incorporates uncertainty in the dispersion estimates and uses an F distribution with estimated denominator degrees of freedom. The edgeR working negative-binomial dispersion alone omits that second component.

In the earlier [GSE145030](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145030) class fit, four of 460 transcripts passed the Wald threshold. Each had zero estimated counts in all three 48-hour samples and positive counts in all three 72-hour samples. Both methods estimated increases. The smallest edgeR adjusted P value was 0.116. As a diagnostic we held the edgeR statistic fixed. Using a large-sample chi-square reference yielded four discoveries, of which only two coincided with the Wald calls. The finite F reference yielded none. The four Wald hits had a median of 10.04 denominator degrees of freedom. Finite sample uncertainty mattered, and differences in the fitted statistics also changed the ranking.

| Focal family, near panel | Rows | Wald | Robust QL | Shared | Wald only | QL only |
|---|---:|---:|---:|---:|---:|---:|
| Brassicaceae | 5,154 | 574 | 461 | 445 | 129 | 16 |
| HS2 family (taxon 35461) | 24 | 13 | 12 | 12 | 1 | 0 |

The two methods agreed on direction for all 590 plant and 13 HS2 candidates significant by either test. Twenty-eight plant rows had unavailable Wald P values. Robust QL retained 454 of its 461 plant calls in the whole-cohort comparison. In HS2, only five of 12 QL calls persisted. The 24 sequences account for 0.70–0.88% of the selected HS2 counts in freshwater and 1.74–1.85% in marine libraries. Of 8,606 sequences, 5,954 had no reported protein or nucleotide competitors in the near extension. The small fitted subset cannot represent the entire culture.

Use [diagnostics](scores/diagnostics.tsv) for the stepwise comparison. The lr_de and lr_edge columns count likelihood-ratio rejections with different working dispersions. The q_chi and q_f columns change the reference distribution for a fixed statistic. The ql column is the actual robust test. The ql_trend column enables the abundance trend. Only the fitted Wald and QL results are candidates for reporting. The [candidate list](scores/candidates.tsv) uses within-group BH for diagnostic membership and includes the original reported BH values. The omission check compares normalized means after dropping each library with fixed offsets and a 0.5 pseudocount. It does not refit the model.

## Calibration under known changes

We kept the original Wald primary analysis intact. The initial simulation showed excess false positives. We then [specified a second experiment](repeat.json) with independent seeds, the same mean dispersion of 0.23 and either constant or variable dispersion. Each group represents an independent trial with its own adjustment. There were 32 trials per initial setting and 64 per repeat setting, 640 trials altogether.

| Variable dispersion | Samples per arm | Null trials with any call | Mean false fraction with signal | Twofold power | Fourfold power |
|---|---:|---:|---:|---:|---:|
| DESeq2 Wald | 3 | 44/64 | 11.03% | 19.77% | 68.67% |
| Robust QL | 3 | 2/64 | 4.68% | 3.85% | 46.43% |
| DESeq2 Wald | 8 | 25/64 | 6.84% | 60.47% | 83.78% |
| Robust QL | 8 | 4/64 | 4.09% | 55.23% | 81.98% |

With three samples per arm, switching from variable to constant dispersion reduced the number of complete-null trials with a Wald discovery from 44 to 11 of 64. The corresponding QL counts were two and five. With variable dispersion, 135 of 150 false Wald calls under the complete null came from the third of genes with the greatest dispersion. Variation among genes exacerbated the problem. It did not explain every discrepancy.

We recommend robust QL provisionally for prospective runs of this model, with Wald estimates retained for comparison. Power is limited with three samples. These simulations assume independent negative-binomial counts, balanced signals and one factor. They do not establish universal error control, model community turnover or identify which real-data discoveries are false. The [trial summaries](scores/trials.tsv) include Monte Carlo standard errors. Power uses every planted change in the denominator, including filtered features.

[Model calls and skipped fits](scores/fits.tsv) · [Method overlap](scores/agreement.tsv) · [Counts by library](scores/cohort_shares.tsv) · [Recovery and abstentions](scores/channels.tsv) · [Reference assemblies](sources.tsv)
