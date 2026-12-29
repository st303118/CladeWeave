# Reproduce the mixed-transcriptome validation

Start in the software directory. Use the [pinned source list](sources.tsv) and the two masked panels from the [previous species test](../transfer/USAGE.md). Set `X` to that test's panel directory, containing base and broad FASTA files and panel.json. Use the same taxonomy snapshot. The hashes in the bundled panel receipt identify the exact version. A live update to UniProt, the taxonomy or an assembly annotation can change the comparison. The challenge stops on a mismatched reference panel.

The validation used Python 3.12.9, DIAMOND 2.2.9 and minimap2 2.30 on Linux. All queries are public. No reads, study assemblies or expression estimates are needed. The two field data downloads are byte ranges. The preparation scripts check the range digests and the extracted MMETSP member. They do not validate the remaining bytes of the source archives.

```sh
set -eu
X=../species_test/panel
R=../references
C=community/mixtures
B=../mixed_inputs
mkdir -p "$B"
python "$C/fetch.py" "$C/sources.tsv" "$B/inputs"
curl -fsSL --range 0-8388607 --max-filesize 8388608 \
  https://zenodo.org/records/3247846/files/mmetsp_dib_trinity_zenodo.fasta.tar.gz -o "$B/length_prefix"
python "$C/profile_input.py" "$B/length_prefix" "$B/lengths.fa"
curl -fsSL --range 0-2097151 --max-filesize 2097152 \
  https://www.genoscope.cns.fr/tara/localdata/data/Geneset-v1.5/MATOU-v1.5.fna.gz -o "$B/matou.part"
python community/tara_sample.py "$B/matou.part" "$B/field.fa"
python "$C/replay.py" --inputs "$B/inputs" --lengths "$B/lengths.fa" --field "$B/field.fa" \
  --previous "$X" --tax "$R" --threads 15 --out ../mixed_test
```

The replay runs the two panels in series to limit memory use. Independent searches may run concurrently with separate outputs. No rules are fitted during this test. For reuse of completed searches, the following commands produce new summaries. Use a fresh output path for each command.

```sh
set -eu
C=community/mixtures
B=../mixed_test
python "$C/evaluate.py" "$B/blind" "$B/queries.audit.json" "$B" "$B/rescore"
python "$C/stability.py" "$B/rescore" "$B/rescore_diagnostics"
python "$C/standalone.py" "$B/blind" "$B"
```

## How the test was constructed

1. Download annotated RNA and coding FASTA files from [NCBI Genomes](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genomeftp/). Verify each compressed file against its assembly manifest. Match each spliced mRNA to one distinct complete coding sequence from the same gene. Retain one transcript per locus and exclude loci used in the previous species test.
2. Draw lengths from the 27,492 assembled sequences in [MMETSP0492](https://zenodo.org/records/3247846). Cap each draw at the length of the chosen transcript. Pick the start coordinate and strand at random. The common, rare and absent pools are disjoint. Their composition is defined by transcript counts and does not simulate expression, read counts or biomass.
3. For 600 additional loci with sufficiently long untranslated sequence, compare an annotated mRNA, its complete coding sequence, 180 bases centered on a coding boundary and 180 bases entirely within a UTR. Each locus contributes four paired views. Never pool these as independent observations. The untranslated bases are taken from the annotated spliced sequence outside its CDS.
4. Include 5,000 real [Tara Oceans MATOU](https://www.genoscope.cns.fr/tara/) records as an unlabeled check. The prefix is a convenience sample. It does not represent a randomized ocean community.
5. Remove references matching the 15 test taxa or their descendants. Keep other species in the same genus when available. Remove reference records containing exact nucleotide queries in either orientation or their complete in-frame coding segment of at least 30 amino acids. Verify the contents of the larger panel and prove the smaller panel is its exact prefix. Search opaque identifiers with the same settings on both panels.
6. Compare the two upper tiers in each panel. Preserve the paired recovery decisions separately. Repeat the profiles in exploratory mode and with two different focal targets. Check all labels and roles against the original catalogs. Score the known-source mixtures, controls and unlabeled field records separately.

## Interpretation

Read [the predefined screen](protocol.json) before interpreting the results. These are project decisions for progression to a DE module. They are not published standards. The reporting groups are broad clades. A correct clade assignment may come from an organism other than the focal species.

In metrics.tsv, recall uses only sequences whose true group exists in the map. Precision counts incorrect labels on out-of-map sequences unless the row explicitly says mapped. The recovery_only rows refer only to additions that have no expanded primary assignment. In predictions.tsv, the two taxid fields describe reference matches, not species identifications. In target_sources.tsv, read the counts by actual source. The hypothetical host table asks what fraction of the red-algal labels would belong to one source if the entire group were used as a species proxy. It does not train or evaluate a species classifier.
