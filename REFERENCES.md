# Build a reference directory

Run these commands from the CladeWeave directory. Choose a new destination. The default build downloads seven versioned NCBI RefSeq coding sequence files by HTTPS, checks their sizes and SHA-256 hashes, and writes both panels and their taxonomy together.

```sh
./cladeweave refs build --out ../refs
./cladeweave refs verify --refs ../refs
```

Use `../refs` for both `--panels` and `--taxonomy` with [classify.py](CLASSIFY.md). Both reporting modes use the same files. The search step builds the DIAMOND and minimap2 indexes. To run the builder directly, replace `./cladeweave refs` with `python3 -B cladeweave_refs.py`.

The compact build transfers 36,946,702 bytes and writes about 307 MB. Allow 400 MB of free space for the builder and additional space for searches. It processes one assembly at a time and requires Python 3.9 or later and curl. Only public NCBI files are requested. No query sequences leave the computer.

## What the compact panel covers

The panel is intended for installation checks, examples and small comparisons where these references are relevant. Five assemblies form the base panel. Two more algae extend it. The four represented groups cover a small fraction of eukaryotic diversity. A missing competitor can make an unrelated reference look convincing. An empty focal result cannot establish absence. For a field sample, include close relatives and plausible competing taxa, document any gaps and evaluate independent material before interpreting assignments.

| Panel | RefSeq assembly | Organism | Group | Class taxid | CDS pairs |
|---|---|---|---|---:|---:|
| Base | GCF_000091205.1 | *Cyanidioschyzon merolae* 10D | Rhodophyta | 2797 | 4,691 |
| Base | GCF_000092065.1 | *Ostreococcus lucimarinus* CCE9901 | green_plants | 1035538 | 5,849 |
| Base | GCF_000146045.2 | *Saccharomyces cerevisiae* S288C | fungi | 4891 | 5,624 |
| Base | GCF_000150955.2 | *Phaeodactylum tricornutum* CCAP 1055/1 | stramenopiles | 33849 | 8,727 |
| Base | GCF_000001735.4 | *Arabidopsis thaliana* | green_plants | 3398 | 45,290 |
| Broad addition | GCF_000350225.1 | *Chondrus crispus* | Rhodophyta | 2806 | 7,256 |
| Broad addition | GCF_000090985.2 | *Micromonas commoda* | green_plants | 1035538 | 8,803 |

The base FASTAs contain 70,181 paired records and 97,030,632 nucleotides. Both broad FASTAs preserve their base entries and contain 86,240 pairs and 119,244,228 nucleotides. *Arabidopsis* contributes more than half the broad records. The compact collection differs from the [larger benchmark panels](community/fine/REPRODUCE.md). Its coverage and error rates require separate evaluation. Matches to these seven source assemblies can test file handling and recovery of known material. They cannot measure accuracy for a withheld organism.

The [source manifest](references/compact.json) records assembly versions, directory names, taxids, groups and compressed-file hashes. Six entries come from [the RefSeq source list](community/assemblies.tsv) and the seventh from [the TAIR10.1 inputs](community/fine/inputs.json). The two [NCBI Taxonomy](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/) files are exact row subsets of the dump identified by the `nodes` and `merged` hashes in the [archived panel manifest](community/coverage/evidence/panel.json). The 77 nodes retain each assembly taxid, all reporting roots in [lineages.tsv](lineages.tsv) and every ancestor up to taxid 1. The 33 merge rows map directly to retained taxids. Other taxa need an appropriate taxdump. A reporting root alone supplies no reference sequences.

Each protein is the standard-code translation of its paired CDS, with the terminal stop omitted. The builder keeps sequences of 300–7,500 unambiguous DNA bases in whole codons, from ATG to a single terminal stop. It excludes records without protein accessions and records marked partial, pseudogenic or exceptional, including explicit frame or translation-table annotations. The protein header preserves the accession, organism and annotated protein title when available. Nucleotide headers use `cds_ACCESSION taxid=NUMBER`. Protein and nucleotide matches to the same CDS share a source.

## Offline builds and custom data

To avoid downloads, place each original gzip file under `inputs/ASSEMBLY/cds_from_genomic.fna.gz`, for example `inputs/GCF_000001735.4/cds_from_genomic.fna.gz`. The builder checks the compressed bytes. Recompressing a file changes its hash. For clusters without internet access on compute nodes, transfer either these inputs or the completed reference directory and verify it at the destination.

```sh
./cladeweave refs build --inputs inputs --out ../offline-refs
./cladeweave refs verify --refs ../offline-refs --manifest references/compact.json
```

For a different selection, copy [compact.json](references/compact.json) and edit its source list. Each `base` source goes into both panels. Each `broad` source adds records to the expanded panel. Provide at least two base lineages and one addition. Use the assembly's actual taxid and group, and check the organism and accession against its NCBI assembly report. The builder validates the taxid against the supplied tree. It cannot establish that a manually entered taxid identifies the sequence source.

Use versioned GCF or GCA accessions and the corresponding directory name from [NCBI assemblies](https://ftp.ncbi.nlm.nih.gov/genomes/all/). The expected remote filename is `DIRECTORY_cds_from_genomic.fna.gz`. Measure `bytes` with `wc -c` and `sha256` with `shasum -a 256` or `sha256sum` after verifying provider checksums. Set the two `taxonomy` digests to the hashes of your extracted `nodes.dmp` and `merged.dmp`. Use one consistent taxonomy snapshot. By default the builder reads those files next to the manifest. The following command uses a separate folder.

```sh
./cladeweave refs build --manifest my-sources.json --taxonomy taxdump \
  --inputs inputs --out ../study-refs
./cladeweave refs verify --refs ../study-refs --manifest my-sources.json
```

Omit `--inputs` to fetch the pinned NCBI files. The builder limits downloads to 1 GiB compressed per assembly and 4 GiB total, with a 4 GiB expanded limit per source. A full taxonomy and many accessions require more memory than the compact panel. Both search panels must stay within the single-index limit of 3.9 billion nucleotides.

For existing protein and nucleotide panels, follow the [header requirements](COMMUNITY.md) and place `base.faa`, `base.fna`, `broad.faa` and `broad.fna` together. Check them locally with the command below. For external files without a builder receipt, verification checks sequence alphabets, unique identifiers, taxid paths, competing groups, nucleotide limits and preservation of every base record in its larger panel. Keep the original source identities and release records separately.

```sh
./cladeweave refs verify --refs panels --taxonomy taxdump
```

## Keep the build record

Keep `manifest.json` and `receipt.json` with the six data files. The receipt records the builder and lineage map hashes, records read, exclusions, retained counts and output hashes. Verification rechecks the files against the receipt. The compact FASTAs also have independent pinned hashes in the builder. Supply `--manifest` to compare the stored recipe to a trusted copy. Checksums detect changes relative to the recorded files. They cannot authenticate an untrusted custom receipt.

If a public file has changed, the build stops before publishing the output directory. Recover the pinned compressed file from a trusted copy or review and record a new release as a separate custom panel. Preserve the original build for analyses that depended on it.
