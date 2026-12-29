# Finding additional candidates in sparsely sampled lineages

A transcript may match only a distant relative. This optional second profile reports candidates that have a single consistent protein assignment but fall below the original reporting rule. The original profile still counts only corroborated and supported candidates.

## Use

Start with a completed [protein and nucleotide annotation](COMMUNITY.md). Supply the same transcript FASTA. Both profiles use the same alignments, abundance estimates and reporting groups. The tool inherits the baseline mode and focal label. Use `--mode both` when running the original annotation to obtain both views.

```sh
python sensitive.py --fasta transcripts.fa --baseline combined --out sensitivity
```

Read `changes.tsv` first. The two middle columns count the extra assignments from each rule. The unresolved row decreases by their sum. `recovered.tsv.gz` lists the individual changes and alignment statistics. In each catalog, `basis=recovered` identifies additions. `info:tier` and `info:baseline` retain the initial evidence tier and profile call. `info:recovery` records the rule applied. All other evidence and fragment columns carry over. The focal any-match list stays unchanged.

Only tentative protein assignments with one reporting group among near-best matches qualify. The protein annotation must lack a compartment warning. The nucleotide search must have no hit or only limited alignment, with no different named group in its candidate window. A conflict or a weak tie that blocked the original assignment still blocks recovery. Neither sample abundance nor the focal label enters either rule.

| Rule | Aligned amino acids | Identity | Query coverage | Protein coverage | Maximum E-value |
|---|---:|---:|---:|---:|---:|
| Extended alignment | ≥100 | ≥35% | ≥65% | ≥50% | 1e-20 |
| Short fragment | 40–59 | ≥50% | ≥70% | No extra minimum | 1e-9 |

These cutoffs were developed using the first two [public challenges](community/README.md). A conserved region can match the wrong lineage when closer relatives are missing. Report the recovered fraction separately, particularly for short sequences.

## Held-out loci

The third challenge used 7,650 new loci from the same eleven public source organisms. The reference panel excluded nine source genera and two source species for which a congener was retained. Exact test sequences were masked before the searches. The 2,000 short fragments and their shuffled controls share loci with the full-length test. These rows cannot be pooled as independent observations.

| Test | Correct before | Correct after | Wrong before | Wrong after | Unassigned after |
|---|---:|---:|---:|---:|---:|
| Full coding sequences, 2,000 | 946 | 1,145 | 2 | 5 | 850 |
| 180-base fragments, 2,000 | 583 | 828 | 1 | 3 | 1,169 |
| One percent red algal, 5,000 | 2,321 | 2,814 | 11 | 20 | 2,166 |
| Red algae absent, 450 | 212 | 254 | 0 | 0 | 196 |

Among the 202 new assignments in the full-length test, 199 were correct. The gain varied by lineage. Red-algal recall rose from 80/200 to 98/200 and haptophyte recall rose from 21/200 to 36/200. In the rare mixture, red-algal recovery rose from 24/50 to 28/50 without a false red-algal call. Both profiles assigned one short non-red fragment to Rhodophyta. All 2,000 shuffled controls stayed unresolved. Of 200 sequences from a group outside the reporting map, five received an incorrect label initially and six did after recovery.

These results measure broad lineage assignment of coding sequences. They cannot establish the origins of individual environmental transcripts, particularly untranslated or chimeric sequences. Changing the panel can change the tradeoff. In the first, sparser development panel, 19 of 185 additional full-length calls were incorrect.

[Per-group scores](community/results/holdout/metrics.tsv) · [New calls by rule](community/results/holdout/added.tsv) · [Predictions](community/results/holdout/predictions.tsv) · [Sources](community/results/holdout/challenge.json) · [Reference audit](community/results/holdout/blind.audit.json)

## Reproduce the held-out comparison

Use the reference files from the [public panel setup](community/README.md) including the unmasked extended panel. Match the source hashes for exact comparisons. The archived challenge used Python 3.12.9, DIAMOND 2.2.9 and minimap2 2.30. The first two truth tables in this package supply the excluded loci. Use a new output directory.

```sh
set -eu
R=../references
B=../holdout
python community/challenge.py "$R/refseq" "$R/extended" "$R" "$B" community/results --fresh
python community/audit.py "$R/refseq" "$R" "$B"
python search.py index --proteins "$B/panel.faa" --out "$B/db" --threads 14
python annotate.py --mode both --target Rhodophyta --threads 14 --fasta "$B/queries.fa" \
  --db "$B/db" --nucleotide "$B/panel.fna" --nodes "$R/nodes.dmp" \
  --merged "$R/merged.dmp" --out "$B/baseline"
python sensitive.py --fasta "$B/queries.fa" --baseline "$B/baseline" --out "$B/sensitive"
python community/assess_recovery.py "$B" "$B/baseline" "$B/sensitive" "$B/results" community/results
```
