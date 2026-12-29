# Mixed transcriptomes and readiness for expression analysis

[Interactive results](report.html) · [Methods and reproduction](REPRODUCE.md) · [Predefined screening criteria](protocol.json) · [Predictions](results/predictions.tsv) · [Separate recovery list](results/recovery_only.tsv)

**Decision.** The software can profile broad lineages in mixed samples. Keep automatic host-specific differential expression disabled. The expanded panel missed three project checks, and a broad lineage can contain several plausible hosts. No DE model was fitted. The public validation did not change the original study or the classifier thresholds.

## How the classifier performed

We mixed distinct transcript fragments from 15 eukaryotic species at three known proportions of Rhodophyta. The fragments follow the length distribution of an assembled transcriptome, capped at each source transcript's length. The median was 453 bases. Of the 7,000 fragments, 5,236 contained part of a coding sequence. A further 166 fell entirely within annotated UTRs.

Both modes assigned the same lineages to all 14,400 records across the mixtures and additional controls. Separate reruns on saved evidence, with no target, Rhodophyta as the focal group and stramenopiles as the focal group, reproduced all assignments. These checks measure consistency. They do not constitute independent biological replication.

| Profile | Correct | Incorrect | Recall | Precision |
|---|---:|---:|---:|---:|
| Original panel, upper tiers | 1,694 | 118 | 29.18% | 93.49% |
| Expanded panel, upper tiers | 1,963 | 117 | 33.81% | 94.38% |
| Recovery only | 74 | 22 | 1.27% | 77.08% |

Recall uses the 5,806 fragments from groups the classifier can name. Precision includes errors on all 7,000 fragments. The 96 recovery calls do not overlap the primary assignments. The expanded panel improved both measures when we omitted each species in turn. However, overall precision fell short of the 95% project screen. Two species outside the group map, *Capsaspora owczarzaki* and *Guillardia theta*, accounted for 81 of 117 errors. Omitting them from evaluation would raise apparent precision to 98.20%.

[Scores by source, length and region](results/metrics.tsv) · [Errors](errors/incorrect.tsv) · [Leave-one-species-out comparison](diagnostics/leave_one_out.tsv)

## Can a red-algal label identify the host?

| Mixture | True red-algal loci | Correct primary calls | False primary calls |
|---|---:|---:|---:|
| Common | 1,000 | 397 | 0 |
| Rare | 30 | 10 | 0 |
| Absent | 0 | 0 | 1 |

The pooled red-algal precision was 407/408 (99.75%). Recall was 407/1,030 (39.51%), down slightly from 414/1,030 with the original panel. Only ten calls were available in the rare test, below the prespecified minimum of 20. No false call among ten predictions provides limited evidence about precision at low prevalence. The expanded panel also missed the zero-false-call criterion for the absent mixture.

All 397 red-algal calls in the common mixture were correct at the lineage level. If *Porphyra dioica* were the intended host, only 112 of those calls (28.2%) would come from the target species. Another 114 came from *P. linearis* and 171 from other red algae. The classifier was designed for broad groups. Species-level claims would require additional evidence.

The one false red-algal call came from a 612-base fragment of *G. theta* locus GUITHDRAFT_144266. Three near-best protein hits covered two red algae. The best alignment had 66.3% identity over 187 amino acids and no corresponding nucleotide hit. Both panels made the same call. *G. theta* has a complex gene history involving a red-algal endosymbiont ([Curtis et al., 2012](https://www.nature.com/articles/nature11681)). That history makes shared homologs plausible. These matches cannot determine the evolutionary history of this particular locus.

[Group counts](results/focal.tsv) · [Source identities](results/target_sources.tsv) · [Host scenarios](diagnostics/host_proxy.tsv) · [Competing matches](errors/false_focal_hits.tsv)

## Effect of untranslated sequence

In 600 matched loci the primary classifier made 175 correct assignments for the coding sequences, 76 for their full mRNAs, 11 for 180-base coding–UTR junctions and five for UTRs alone. Only 480 of the 600 loci had a source group on the map. We deliberately chose loci with at least 180 bases of UTR, so this comparison overrepresents long UTRs.

Of 101 correct coding assignments that became unresolved with the full mRNA, 93 retained the same best protein accession. In 62 cases the alignment covered less than half the query. The remaining 39 had limited single-source evidence. The current whole-transcript coverage rule can penalize an intact coding region when the UTR is long.

[Paired changes](results/paired.tsv) · [Lost assignments](errors/lost_on_mRNA.tsv) · [Coverage by lineage](diagnostics/coverage.tsv)

## Field check and next decision

In the first 5,000 Tara Oceans MATOU records, the classifier made 512 primary calls, flagged 76 separate recovery candidates and left 4,412 unresolved. The origins of these records are unknown. These counts describe the tested catalog excerpt, not community abundance or validated accuracy.

Before automatic selection for DE, test references from omitted groups, particularly cryptophytes and close animal relatives. Evaluate protein coverage relative to an independently called coding region while retaining checks for competing matches and short alignments. Use fresh sequences to test any revised rule. For a host-specific study, require evidence distinguishing the intended species from its relatives or explicitly limit the question to lineage-level expression. Separately validate assignment of ambiguous reads and the expression model on mixtures with known abundance changes.

[Field profile](results/field.tsv) · [Mode checks](standalone.json) · [Decision record](results/validation.json) · [Input audit](queries.audit.json) · [Panel audit](panel.audit.json)
