# What happens when the closest species is missing?

The revised classifier withheld all 34 incorrect species calls in this test. It also lost 231 correct calls. Only 228 of 2,400 transcripts from represented species retained a species label. **Use broad lineages for exploratory profiling. Automatic species-specific differential expression remains disabled.**

[Interactive report](report.html) · [Species scores](results/by_species.tsv) · [Assignments by source](results/confusion.tsv) · [Lineages and recovery](results/lineages.tsv) · [Expression results](results/expression.tsv) · [Reproduction](REPRODUCE.md)

## Reference challenge

We drew 160 intact coding sequences and 80 internal fragments from each of 20 algal assemblies. The species panel contained 11 independent samples across five genera. Ten query species had a different sample in that panel. Ten had only relatives. The source labels follow the NCBI assembly records, including two unnamed *Coccomyxa* taxa and a provisional *Cyclotella* identification. These labels may themselves contain errors.

The draw excluded previously tested locus tags and protein accessions from the three earlier challenges. Some species and assemblies recur across benchmarks. We used the earlier *Skeletonema* errors to develop the new rule. This is a new sequence draw, not an entirely new set of taxa.

The protein and nucleotide panels used for **lineage** assignment exclude all 20 query species, even those represented in the separate species panel. An independent scan of 1,322,236 proteins and 593,257 nucleotide references found no excluded taxon or exact challenge sequence under the specified masks. Sequence homologues remain. The species comparison intentionally permits matches to a different reference sample of the same species.

| Species rule | Correct calls | Incorrect calls | Correct / represented queries |
|---|---:|---:|---:|
| Earlier rule, 11 species | 459 | 34 | 459 / 2,400 (19.1%) |
| Revised rule, 11 species | 228 | 0 | 228 / 2,400 (9.5%) |
| Earlier rule, *S. dohrnii* removed | 413 | 0 | 413 / 2,160 (19.1%) |
| Revised rule, *S. dohrnii* removed | 223 | 0 | 223 / 2,160 (10.3%) |

The earlier rule assigned 33 *S. marinoi* sequences and one *S. japonicum* sequence to *S. dohrnii*. All 34 failed the revised length or identity checks. The additional marker check rejected one other candidate. These data cannot establish an independent benefit from the marker check. Genus agreed with the source for all 493 earlier candidates. All five genera were represented, so this result says little about a completely absent genus.

We removed the *S. dohrnii* reference and reran the alignments. Neither rule reassigned those 240 queries to another species. As a separate follow-up, we added the genome of another *S. marinoi* strain. This reduced errors under the earlier rule from 34 to 11 but introduced errors in the other direction. Eight *S. dohrnii* transcripts matched *S. marinoi*. The screened panel retained one true *S. dohrnii* call and no *S. marinoi* calls. The added genome had no equivalent deposited coding sequence file. Introns and the use of a local nucleotide aligner limit this comparison. It did not enter the expression benchmark. See the [extra reference test](results/extra_reference.tsv).

Focal and exploratory classifications agreed for all 4,880 queries, including 80 artificial chimeras. We checked two focal targets. Of the 4,800 single-source queries, 2,414 received the correct broad label, four received an incorrect label and 2,382 remained unresolved. The separate recovery list contained 407 of those unresolved queries, 401 with correct labels. Two more had coding evidence only. Four chimeras received a broad label and none received a species label. These artificial joins combine two genera and do not test every source of assembly error.

## Effect on differential expression

We quantified 54 simulated paired-end libraries with Salmon against all 4,800 single-source templates. Three independent trials used the same sequences and new draws of counts and effects. Each trial contained six baseline libraries, six with a threefold increase in the ten absent species, and six with that same increase plus twofold or fourfold changes in either direction in 20% of transcripts from each represented species. We varied abundance and dispersion across transcripts. Each trial contributed 480 genuine changes across ten represented species. All results below count transcript–trial pairs.

| Membership | Species fits per trial | Calls when only relatives changed | Planted changes tested | Correct detections | Incorrect calls in response comparison |
|---|---:|---:|---:|---:|---:|
| Known, DESeq2 | 10 | 3 | 1,440 | 1,279 | 73 |
| Earlier, DESeq2 | 5 | 179 | 273 | 236 | 181 |
| Revised, DESeq2 | 3 | 2 | 134 | 118 | 6 |
| Known, edgeR | 10 | 1 | 1,440 | 1,274 | 58 |
| Earlier, edgeR | 5 | 175 | 273 | 236 | 181 |
| Revised, edgeR | 3 | 1 | 134 | 116 | 4 |

Of the 179 apparent DESeq2 responses when only relatives changed, 178 occurred in the earlier *S. dohrnii* set. That set contained 34 mislabeled transcripts among 80. The revised screen retained only five, so *S. dohrnii* was **untested**. Only *Galdieria sulphuraria*, *Volvox reticuliferus* and *Cyclotella atomus* retained enough features for a fit. None met the prespecified 50% species recall criterion.

DESeq2 recovered 88.1% of the changes that reached testing after screening, but only 8.2% of all planted changes. With known membership it recovered 88.8% overall. Changing the statistical method did little to compensate for lost or mislabeled transcripts. The observed error fractions describe these simulations. Three trials cannot establish false discovery rate control.

Both models used rounded Salmon counts, effective lengths and DESeq2 median-ratio normalization within each assigned species. We retained transcripts with at least 10 estimated counts after rounding in at least six libraries and required 20 retained transcripts per fit. We used a condition model, DESeq2 Wald tests with mean dispersion trend and no automatic outlier replacement or independent filtering, and edgeR robust quasi-likelihood tests with matched offsets. We adjusted finite P values by Benjamini–Hochberg within each method, species, trial, assignment rule and comparison. Calls required an adjusted P value below 0.05. A correct detection also required the correct species and direction.

This test isolates assignment errors. The reference used for quantification contains every simulated transcript. It omits untranslated regions, unassembled transcripts and true strain mixtures within species. Mapping 25,189,426 of 25,189,432 fragments in this setting says little about mapping rates in field samples. Species-level inference still requires independent evidence of origin and adequate coverage. A failed or skipped fit gives no evidence that a species was unresponsive.
