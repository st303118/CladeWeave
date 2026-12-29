# Public mixed-community validation

The reference panel combines UniProtKB with RefSeq proteins and coding sequences from 16 assemblies. The benchmark uses 11 additional test organisms relative to the previous four-species exercise. *Chondrus crispus* and *Thalassiosira pseudonana* also occur in the unmasked application panel. We remove their genera from **both** reference types before scoring. The other test taxa enter as query sources only. See [assembly accessions and source URLs](assemblies.tsv).

## What the tests measure

The first two rounds each use 3,150 distinct loci. A [third round](../SENSITIVITY.md) tests recovery on 7,650 disjoint loci. The program samples one complete, unambiguous standard-code coding sequence per locus, 300–6,000 bases long. It randomizes strand and replaces identifiers before searching. The mixed samples share one search because each query is classified independently. No labels or mixture proportions enter the decision.

| Test | Composition |
|---|---|
| Balanced | 200 coding sequences from each of ten organisms representing seven reporting groups |
| Short | An in-frame 180-base fragment from every balanced locus |
| Shuffled | Base-shuffled versions of the fragments, with strand randomized |
| Rare | Five red-algal sequences among 500, with 55 from each other organism |
| Absent | 450 sequences from the nine other organisms |
| Outside | 200 *Monosiga brevicollis* sequences whose lineage has no reporting group |

These are mixtures of transcript sequences. They do not simulate library construction, assembly errors, abundance, or RNA proportions. The short and shuffled tests reuse balanced loci. Do not pool their denominators. We withheld the genus of nine sources. Only the species was withheld for *Dictyostelium purpureum* and *Ostreococcus tauri*, allowing their relatives in the same genus. Both panels remove exact query proteins and exact tested fragments. The audit checks source membership and searches the retained references for prohibited records.

In the first round, `prior` uses the earlier UniProt-only panel with the same exclusions. In the second, `prior` uses the first round's UniProt + RefSeq strategy on new loci with both evidence sources and the same tier thresholds. This paired comparison isolates the addition of 11 unreviewed proteomes selected after the first test. It measures transfer to different genes in the same species. It cannot establish generalization to new organisms.

The remaining columns have consistent definitions across rounds. `expanded_protein` uses all comparable protein calls before tiering. `protein_tiered` applies the protein support rule without nucleotides. `combined` includes corroborated and supported assignments. `corroborated_only` restricts output to the upper tier. Precision is the fraction of predictions of a lineage that are correct. Recall is the fraction of known members recovered. Empty rates indicate that a denominator is absent or the test is a control.

## Results

On 2,000 full coding sequences in [round one](results/first/metrics.tsv), the original protein panel gave 774 correct assignments and 133 errors. Adding RefSeq and applying the two upper tiers with both searches gave 788 correct assignments and nine errors. Only 16 of 200 red-algal sequences were recovered.

The [second round](results/second/metrics.tsv) tested the effect of adding 11 proteomes while keeping the criteria and nucleotide evidence fixed.

| Queries | Protein panel | Correct | Incorrect | Unresolved | Precision | Recall |
|---|---|---:|---:|---:|---:|---:|
| Full CDS | Base | 764 | 16 | 1,220 | 97.95% | 38.20% |
| Full CDS | Extended | 927 | 9 | 1,064 | 99.04% | 46.35% |
| 180 bases | Base | 471 | 13 | 1,516 | 97.31% | 23.55% |
| 180 bases | Extended | 557 | 9 | 1,434 | 98.41% | 27.85% |

The extended panel recovered 71 of 200 red-algal coding sequences, up from seven on the same loci. It recovered 36 of 200 corresponding fragments and made one false red-algal call among other fragments. The rare mixture yielded zero of five red-algal sequences. The absent mixture produced no false red-algal calls. Seven of 200 sequences outside the reporting groups received incorrect assignments. All shuffled controls remained unassigned.

Nucleotide support had mixed effects. Compared with tiered protein evidence alone, the combined rule recovered 61 more short sequences and 11 fewer full coding sequences overall. Both methods made nine errors in each test. Among the full coding sequences, the corroborated tier contained 103 correct assignments and no observed errors. None of those 103 were red algal. Do not require that tier alone for host selection.

See the [tier breakdown](results/second/tiers.tsv), [individual predictions](results/second/predictions.tsv), [source checks](results/checks.json) and [extended panel identities](results/augmented_panel.json). Neither the error rates nor the tier labels establish accuracy for individual environmental samples.

## Repeat the exercise

Run from the software directory, using the environment and taxonomy files described in [the combined workflow](../COMMUNITY.md). Use a fresh output directory. The commands use versioned RefSeq downloads and the current UniProt release. To reproduce the archived panels use the original release and compare input checksums. Keep study files separate from this exercise.

```sh
set -e
R=../references
python community/fetch.py "$R/refseq"
curl -fL 'https://rest.uniprot.org/uniprotkb/stream?query=%28proteome%3AUP000030680%20OR%20proteome%3AUP000823674%20OR%20proteome%3AUP000001449%20OR%20proteome%3AUP000012073%20OR%20proteome%3AUP000002311%29%20AND%20reviewed%3Afalse&format=fasta&compressed=true' -o "$R/related.faa.gz"
cat "$R/swissprot.faa.gz" "$R/related.faa.gz" > "$R/expanded.faa.gz"
python community/panels.py "$R/refseq" "$R/expanded.faa.gz" "$R/panel"
python community/reproduce.py --inputs "$R/refseq" --base "$R/expanded.faa.gz" \
  --production "$R/panel" --taxonomy "$R" --out ../challenge
curl -fL 'https://rest.uniprot.org/uniprotkb/stream?query=%28proteome%3AUP000007799%20OR%20proteome%3AUP000037460%20OR%20proteome%3AUP000095751%20OR%20proteome%3AUP000218209%20OR%20proteome%3AUP000247409%20OR%20proteome%3AUP000324585%20OR%20proteome%3AUP000751190%20OR%20proteome%3AUP000798662%20OR%20proteome%3AUP001054902%20OR%20proteome%3AUP001224775%20OR%20proteome%3AUP001516023%29%20AND%20reviewed%3Afalse&format=fasta&compressed=true' -o "$R/relatives.faa.gz"
python community/paired.py --inputs "$R/refseq" --production "$R/panel" --previous ../challenge \
  --taxonomy "$R" --extra "$R/relatives.faa.gz" --out ../followup
```

Use `python community/extend.py ../references/panel ../references/relatives.faa.gz ../references/extended` for an unmasked application panel with the extra proteins. Index its panel.faa and pass the matching panel.fna to annotate.py. Do not use a study index for a blinded benchmark.

## Field sample

A separate smoke test used the first 5,000 complete records from [Tara Oceans MATOU v1.5](https://www.genoscope.cns.fr/tara/), with stramenopiles as the focal group. The prefix is a convenience sample from a catalog of marine unigenes. It cannot estimate community composition across the oceans. The program verifies the downloaded prefix hash, not the full 25 GB archive. Individual origins are unknown.

```sh
curl -fL --range 0-2097151 --max-filesize 2097152 \
  https://www.genoscope.cns.fr/tara/localdata/data/Geneset-v1.5/MATOU-v1.5.fna.gz -o ../tara.part
python community/tara_sample.py ../tara.part ../tara.fa
python annotate.py --mode both --target stramenopiles --fasta ../tara.fa \
  --db ../references/index_combined --nucleotide ../references/panel/panel.fna \
  --nodes ../references/nodes.dmp --merged ../references/merged.dmp --out ../tara_result
```

