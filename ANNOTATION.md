# From an assembled transcriptome to annotated profiles

For the combined nucleotide and protein workflow with confidence tiers, see [COMMUNITY.md](COMMUNITY.md). This page covers the protein-only option.

Use one nucleotide FASTA for all samples in the study. Use stable, unique IDs before the first space in each FASTA header. RNA U is converted to T for the translated search, and both strands are searched. Only the standard genetic code is supported in this build. A transcriptome that was filtered for a focal group cannot reveal lineages already removed.

The pipeline is local. It never uploads sequences. This is an experimental protein-similarity classifier. Reference representation can strongly bias the labels, especially for lineages with few sequenced relatives. Do not use the labels alone to discard sequences, claim host identity or select a definitive expression set.

## One-time setup

Python 3.9 or later and DIAMOND are required. The development run used DIAMOND 2.2.9. The standard library handles taxonomy, joins and reporting. Run commands from the software directory. Put references and results outside the software tree.

```sh
conda create -n envrna --override-channels -c conda-forge -c bioconda python=3.11 diamond=2.2.9
conda activate envrna
python -B -m unittest discover -s tests -v
```

Keep the versioned [UniProtKB protein FASTA](https://www.uniprot.org/help/downloads) and [NCBI Taxonomy](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/) inputs used for each analysis. This example downloads public reference data. Skip it if local files are available. Record the release dates, verify supplier checksums where available and keep a copy. The current-release URLs change.

```sh
mkdir ../references
curl -fL https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz -o ../references/swissprot.faa.gz
curl -fL https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz -o ../references/taxdump.tar.gz
tar -xzf ../references/taxdump.tar.gz -C ../references nodes.dmp merged.dmp
curl -fL 'https://rest.uniprot.org/uniprotkb/stream?query=reviewed%3Atrue&format=tsv&fields=accession%2Cgo_id%2Cec%2Cxref_interpro%2Cxref_pfam%2Cxref_kegg&compressed=true' -o ../references/functions.tsv.gz
python search.py index --proteins ../references/swissprot.faa.gz --out ../references/index
```

The indexer accepts a UniProt FASTA with sp or tr headers, unique primary accessions and OS and OX fields. No external subject-to-taxon map is needed. Include both close relatives and plausible competing lineages. Avoid choosing reference species after looking at expression. A reference restricted to the presumed target cannot test alternative origins. For a custom index, concatenate compatible protein FASTAs without duplicate accessions and pass the combined file to the same index command. A reviewed-only function table does not provide cross-references for additional unreviewed entries.

## Analyze

```sh
python annotate.py --mode both --target Rhodophyta \
  --fasta ../assembly.fa --db ../references/index \
  --nodes ../references/nodes.dmp --merged ../references/merged.dmp \
  --functions ../references/functions.tsv.gz --threads 4 --out ../run01
```

Use `--mode exploratory` without a target for a mixed sample. Use `--mode focal --target LABEL` for one focal profile. The workflow searches once when both reports are requested. The label is an exact match in [lineages.tsv](lineages.tsv). Change the reporting groups with `--groups FILE`. Each row has an NCBI clade taxid and a unique label. Roots must be disjoint. Replace an encompassing group if you subdivide it. Unrepresented lineages remain unresolved. The built-in groups are intentionally broad and do not all have the same taxonomic rank.

Optional inputs:

- `--functions` takes the UniProt tab-separated fields in the exact order above. Cross-references are joined to the displayed top accession. They are properties of that reference protein, not independently detected transcript domains, enzyme activities or pathways.
- `--abundance` takes a TSV beginning with transcript_id and length_nt followed by fragments:SAMPLE columns, one row per ID. The importer ignores old class and annotation fields. Use estimates from the same complete assembly, never TPM. Verify the original FASTA digest with `--fasta-sha256`. Counts are checked against ID and length. These checks cannot verify sample identity or the quantifier's settings.
- `--matches ../run01/search` reuses a complete search for another taxonomy map or output mode. A different FASTA, index or search policy requires a new search. Choose a new output directory each time. To save the search separately, run `python search.py search --fasta ../assembly.fa --db ../references/index --out ../saved-search` first. This preserves expensive work if reporting fails.

## Decision rules

1. DIAMOND blastx uses sensitive mode, E-value ≤ 10⁻⁵, one HSP per subject and a top-score window of 10%. See the [DIAMOND options](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options). The workflow verifies the union of aligned and unaligned query IDs. It never infers no match from an omitted row.
2. A candidate requires at least 30 aligned amino acids and at least 50% nucleotide query span for the leading match. Equally scoring hits with insufficient coverage prevent a call. The coverage rule can miss transcripts with long untranslated regions.
3. Every returned near-best hit must resolve to the same reporting group. Conflicts, unknown taxonomy, ambiguous coverage and matches outside the map prevent a lineage call. The common ancestor taxid is a description of the matched subjects. It does not identify a species of origin. Multiple taxids can refer to different strains.
4. The focal report compares all returned matches to the focal group with the smaller set passing the rule. A focal near-best match does not override conflicting evidence. Exploratory assignments use the same rules. No abundance or expression information influences classification.
5. The leading protein is chosen by bit score, E-value, query coverage and then accession. Tied descriptions, limited matches and organelle keywords are flagged. A keyword cannot determine nuclear or organellar localization. No-hit transcripts may be untranslated, noncoding, short, divergent or missing from the database.

## Results

Start with `index.html`. Look at the distribution of unassigned queries and the reference composition before interpreting any lineage. See `run.json` for the settings, coverage of the optional function table, checksums and counts.

| File | Contents |
|---|---|
| evidence.tsv.gz | All transcripts, decision reason, displayed protein, gene, taxon, alignment, frame, cross-references and optional abundances |
| subjects.tsv.gz | Returned near-best subjects and alignments for each matched transcript |
| target_matches.tsv | Presence of a focal match within the returned score window, if requested |
| focal/ and exploratory/ | Catalog, per-group totals, optional sample profiles, HTML report and manifest |
| search/ | Checked query map, match records, unaligned IDs and DIAMOND log for a new search |

This module does not perform de novo assembly, read quantification, expression testing, direct domain scans or enrichment. The searchable proteins and taxonomic coverage determine which questions can be answered. Run a blinded benchmark for each intended application before setting confidence levels.
