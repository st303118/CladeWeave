# Can the classifier recognize unfamiliar taxa?

[Run the comparison](USAGE.md) · [Species and assemblies](sources.tsv) · [Validation report](report.html) · [Species scores](results/confirmation/species.tsv) · [Review candidates](results/confirmation/channels/recovery_only.tsv)

We sampled 10,000 distinct coding loci from 16 public eukaryote assemblies. Five source species were used for rule development. The remaining eleven supplied the final test. Nine fall in reporting groups and two have no matching group. Their genera were absent from both search databases. For an unnamed member of Pavlovales we removed its unranked parent clade. The [audit](results/audit.json) checked the sequence origins and found no exact query or translated fragment in the masked references.

The expanded panel adds 14 related species from other genera. It contains 1,306,038 proteins and 503,406 coding nucleotide sequences after masking. The focal mode used Rhodophyta. The exploratory mode used no target. The two views agreed on the lineage of every sequence. They share the same searches and count as one test.

## Primary assignments

Both panels use the same two upper tiers, supported and corroborated. Only the reference panel changed. Recall divides correct assignments by eligible queries. Precision divides correct assignments by all named calls. The two species outside the group map are analyzed separately below.

| Confirmation queries | Panel | Correct | Wrong | Unassigned | Recall | Precision |
|---|---|---:|---:|---:|---:|---:|
| 5,951 coding sequences | Original | 1,241 | 42 | 4,668 | 20.85% | 96.73% |
| 5,951 coding sequences | Expanded | 1,751 | 22 | 4,178 | 29.42% | 98.76% |
| 3,150 fragments of 180 bases | Original | 379 | 12 | 2,759 | 12.03% | 96.93% |
| 3,150 fragments of 180 bases | Expanded | 494 | 8 | 2,648 | 15.68% | 98.41% |

Of the 722 red-algal coding sequences, 357 were assigned correctly with the expanded panel, up from 300. No sequence from another lineage received a primary red-algal label in this test. The gain was concentrated in *Cyanidium caldarium* (124 to 182). *Gracilaria domingensis* went from 176 to 175. The largest gain overall was in *Dictyota dichotoma* (38 to 358). The expanded panel recognized only 77 of 747 haptophyte coding sequences. Some species gained errors, including *Chrysotila haptonemofera* (three to five).

Among 700 coding sequences from *Guillardia theta* and *Capsaspora owczarzaki*, 49 were assigned to an incorrect group, down from 50. Including these controls in the precision denominator gives 96.10% for the expanded panel and 93.10% for the original. The expanded panel left all 3,150 shuffled controls unresolved. It gave no red-algal calls in the 700-sequence target-absent set.

## Review candidates

The [separate review list](results/confirmation/channels/channels.tsv) includes only candidates lacking an expanded upper-tier assignment. Of 319 such coding sequences from mapped groups, 309 were correct and ten were wrong. Of 272 fragments, 265 were correct and seven were wrong. An additional nine out-of-map sequences received incorrect review labels, including one false red-algal call. The [export audit](results/confirmation/channels/audit.json) found zero overlap between primary and review rows.

Across all species the rare mixture contained 33 red-algal loci among 3,300. In the reserved portion alone there were 22 among 2,101. The expanded primary profile recovered 13 of the 22 with no false positives. Of two additional red-algal candidates in the review list, only one was correct. Keep the two categories separate, especially when a target is rare.

## Paired sensitivity check

The [predefined comparison](protocol.json) uses the previous optional profile, including v0.4 recovery, as the comparator. The paired rule checks the two panels for conflicting alignments. A new group cannot replace a previous named assignment. A prior tentative candidate can enter recovery if the expanded run supports the same group under an existing rule. Without that support in the first panel, a new assignment requires either 100 or more aligned amino acids at 50% identity, 65% query coverage, 50% protein coverage and E ≤ 10⁻²⁰, or 40–60 amino acids at 70% identity, 80% query coverage and E ≤ 10⁻¹⁴. Competing groups, disjoint matches and compartment warnings block new recovery.

On the five development species, requiring only the stronger new alignments cost 17 correct coding calls and 12 correct fragment calls overall. Allowing concordant tentative evidence improved these totals by 33 and five relative to v0.4. We fixed the rule before scoring the reserved species. All [nine checks](results/confirmation/checks.json) passed. Correct coding assignments increased from 1,586 to 1,680, with errors falling from 70 to 28. Correct fragment assignments rose from 644 to 673, with errors falling from 33 to 13. Both recall and precision increased when [each source species was omitted in turn](results/confirmation/leave_one_species_out.tsv).

This comparison measures the paired rule, a different view from the expanded primary profile. Do not add the paired totals to the primary counts. The paired rule missed some real red-algal signals. Across all three red algae, including the development species *Rhodosorus marinus*, it recovered 478 full-length loci versus 483 previously. Using all expanded recovery calls without checking the earlier panel gave 2,217 correct coding calls in the reserved test but increased false calls outside the group map from 63 to 69. The paired rule reduced that number to 53.

## Reading the tables

[Development](results/development/metrics.tsv) · [Confirmation](results/confirmation/metrics.tsv) · [All species](results/all/metrics.tsv) · [Predictions](results/confirmation/predictions.tsv) · [Transitions](results/confirmation/transitions.tsv) · [Panel identities](results/panel.json)

The coding row pools non-overlapping loci from balanced, rare and target-absent mixtures. Each short query and its shuffle share a locus with a balanced full sequence. Never add these rows as independent loci. In metrics.tsv, “wrong” describes a true group assigned elsewhere. “False positives” counts incorrect assignments into a predicted group. A blank rate has no meaningful denominator.

| Column | Contents |
|---|---|
| base_upper, broad_upper | Primary calls in the original and expanded panels |
| previous, broad_sensitive | Each panel with its own v0.4 recovery rule included |
| paired | Separate two-panel comparison against previous |
| retained, recovered | Disjoint channels making up paired |
| additional | Subset of recovered absent from previous |
| recovery_only in channels/ | Paired recovery candidates outside broad_upper |

These are tests of broad lineage labels on selected annotated coding sequences and fragments. The reference additions deliberately included relatives. The mixtures sample loci without simulating read abundance, untranslated regions, chimeras or gene expression. The findings cannot establish species identity or a false discovery rate for field samples. No expression analysis was run.
