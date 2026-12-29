# CladeWeave

**RNA-seq analysis for non-model eukaryotes in mixed samples**

CladeWeave compares assembled transcripts with protein and nucleotide references, records competing matches and tests for differential expression within taxonomic lineages. Use **focal mode** to study a group chosen in advance or **exploratory mode** when the sample composition is unknown. Running both modes uses the same sequence evidence.

**Software author** [Sunil Tiwari](https://github.com/st303118) · **Development version** 0.12.0-dev · [Citation](CITATION.cff) · [Changes](CHANGELOG.md)

## Choose a starting point

| What you have | Where to start |
|---|---|
| Paired FASTQ files from independent samples | [Check and trim reads, assemble with Trinity and quantify with Salmon](RAW_READS.md) |
| An assembled transcriptome in FASTA format | [Classify transcripts with two reference panels](CLASSIFY.md) |
| A transcriptome and per-library abundance estimates | [Test expression within a lineage](LINEAGE_DE.md) |
| Existing taxonomic assignments | [Try the example below](#try-a-small-example) |

For new analyses, see [reference setup](community/fine/REPRODUCE.md#build-references-for-new-data) and the [software requirements](RAW_READS.md#prepare-the-inputs). Reference databases and raw libraries are external inputs.

CladeWeave retains every transcript in the catalog. Only primary assignments supported at the requested rank enter expression tests. Coding candidates, recovery candidates and unresolved sequences remain separate. Changes in species composition can affect relative expression within a lineage, especially at broader ranks.

## Validation

The [paired-read trials](community/raw/README.md) use small subsets of 14 public libraries and a two-lineage mixture with known changes. Each public study had enough counts to test one class. The mixture tests the adjustment across two classes. Download the repository and open the [paired-read report](community/raw/report.html) locally to inspect the library counts.

The [model comparison](community/fine/README.md) covers two RNA-seq cohorts and 640 simulations. The reporting default is robust edgeR quasi-likelihood, with DESeq2 Wald tests for sensitivity. The methods can disagree. The [reference coverage tests](community/coverage/README.md) show how missing close relatives affect rank assignments.

## Try a small example

This example uses six artificial sequences and a table of saved calls. It needs Python 3.9 or later and no external database. Run the commands from the repository root. Each run writes to a new directory.

```sh
python3 envrna.py --mode catalog --fasta examples/assembly.fa --out demo/catalog

python3 envrna.py --mode exploratory --fasta examples/assembly.fa \
  --evidence examples/calls.tsv --out demo/exploratory

python3 envrna.py --mode focal --target red_algae --fasta examples/assembly.fa \
  --evidence examples/calls.tsv --target-hits examples/hits.tsv --out demo/focal

python3 -B -m unittest discover -s tests -v
```

Open `report.html` in each output directory. The example has six sequences. Three have a recorded red-algal match, one has agreement on red algae, one has a competing call and one has a different lineage call. Changing the target never changes which lineage wins.

### Inputs for the example

- **FASTA**. Use unique first words in the headers. The reader accepts wrapped sequences, either case and standard IUPAC nucleotide symbols. It rejects gaps, empty records and duplicate IDs. Use the same FASTA for search, quantification and reporting. Pass its original file digest with `--fasta-sha256` to detect changes even when IDs and lengths match.
- **Evidence**. Use a tab-separated table with one row per FASTA record, in any order. Start with `transcript_id` and `length_nt`. Include one or more `call:SOURCE` fields. Optional `fragments:SAMPLE` columns contain nonnegative estimated fragments assigned to each transcript. Each represented sample must have a positive total. Never substitute TPM or percentages. Use `info:NAME` for annotations, conflicts or other metadata. FASTA and tables may be gzipped with extension `.gz`.
- **Focal mode**. Give an exact, case-sensitive group name. The optional `--target-hits` table lists transcripts with any supporting match to the target. Use the four columns in `examples/hits.tsv`. List each ID once and combine sources in the last field. This separate list does not change comparative calls.

Lineage calls must already use one common set of nonoverlapping categories. Reconcile synonyms, mixed ranks and taxon IDs upstream. Do not combine a species from one database with a higher rank from another. Missing values must be explicit. Use `no_hit` when nothing matched, `unresolved` when no call could be made and `mixed` or `unknown_or_mixed` for ambiguous evidence. Never provide a preselected target list as a taxonomic database.

### Reading the imported evidence

| Evidence in the call columns | Output |
|---|---|
| At least two distinct named lineages | Conflict, unresolved |
| Mixed evidence without a conflict | Ambiguous, unresolved |
| One named lineage repeated across sources | Agreement |
| One named call and no other named or mixed calls | Single source |
| No named or mixed calls | No hit if all searches report no hit, otherwise no call |

The program does not weight sources or infer independence. These categories describe imported evidence. Neither agreement nor a single match establishes high confidence, species identity or physical association. Organelle and other review flags are retained as metadata. The import step leaves those flags for review.

- `catalog.tsv.gz` retains every ID, length, imported field, lineage, evidence category and role. The original sequences remain in the source FASTA.
- `lineages.tsv` counts each transcript once. When fragment estimates are available, `samples.tsv` uses each sample's sum of assigned estimates as the denominator. No measure of organism abundance or unmapped reads can be inferred from this table.
- `target_support.tsv` and `target_evidence.tsv.gz` show how the focal evidence compares with the optional any-match list. The detailed table includes any transcript with a focal call or an entry on that list.
- `manifest.json` records file checksums, version, mode, summary statistics and warnings. `report.html` works offline.

## Scope

Exploratory profiling can be one step in a eukaryotic metatranscriptomics study when the sampling design captures a community. For RNA extracted from a selected organism, describe the other signals as co-extracted RNA. Library preparation, database representation, assembly choices and shared sequences affect what is detected. A target-only assembly cannot recover excluded lineages.

The combined classifier records four evidence tiers. Their measured error rates depend on the reference panel and the organisms under study. The generic import path above keeps the classifications supplied by the user.

## Check this build

Run `python3 -B check_release.py` with Python 3.9 or later to verify the saved benchmark tables offline. Add `--search-tools` to run the automated tests with DIAMOND and minimap2 on your path. [Reproduction instructions](community/fine/REPRODUCE.md) cover the independent study fits and known-effect trials. See the [development history](CHANGELOG.md).

## Public benchmarks

[Results, gene-level truth labels and reproduction instructions](benchmarks/README.md) cover four public eukaryotic genomes, two protein panels and separate full-length and short-fragment tests. The expanded reference improved recovery substantially. Neither panel reliably recovers all red-algal sequences.

## Additional guides and benchmarks

- [Field validation](community/field/report.html)
- [Controlled mixtures](community/lineage/report.html)
- [Rank comparison](community/lineage/README.md)
- [Strain comparison](community/strains/report.html)
- [Multi-strain validation](community/strains/README.md)
- [Close relatives and differential expression](community/relatives/README.md)
- [Earlier species tests](community/origin/README.md)
- [Single-panel classifier](COMMUNITY.md)
- [Recover additional candidates](SENSITIVITY.md)
- [Protein-only annotation](ANNOTATION.md)
- [Mixed-community tests](community/README.md)
- [New species test](community/transfer/README.md)
- [Mixed transcripts and DE readiness](community/mixtures/README.md)
