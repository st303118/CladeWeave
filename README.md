# CladeWeave

**RNA-seq analysis for non-model eukaryotes in mixed samples**

CladeWeave compares transcripts with protein and nucleotide references, keeps track of competing matches and tests for differential expression (DE) within lineages. It can assemble paired reads with Trinity or use a transcriptome you already have. Recovery candidates remain visible in the output tables and stay out of DE tests.

[Sunil Tiwari](https://github.com/st303118) · **v1.0.0-beta.1** · [MIT License](LICENSE) · [Citation](CITATION.cff) · [DOI 10.5281/zenodo.25770842](https://doi.org/10.5281/zenodo.25770842) · [Changes](CHANGELOG.md) · [Validation](VALIDATION.md)

[Install](#install-on-linux-or-macos) · [Try the demo](#first-run) · [Prepare your files](#prepare-your-project) · [Run your data](#choose-a-starting-point) · [Read the results](#read-the-results)

## Workflow and example output

[![CladeWeave workflow from paired reads or a transcriptome to focal and exploratory analyses, with results from a simulated two-lineage mixture](CladeWeave-workflow.png)](CladeWeave-workflow.pdf)

[Download the one-page PDF](CladeWeave-workflow.pdf) · [Run the demo](#first-run) · [Check the results](VALIDATION.md#results-on-apple-silicon-and-linux-x86_64)

<details>
<summary>Detailed flowchart of inputs and analysis steps</summary>

```mermaid
flowchart TD
    A[Paired FASTQ] --> B[fastp QC and trimming]
    B -->|No assembly yet| C[Trinity pooled assembly]
    C --> D[Shared transcript FASTA]
    F[Existing transcript FASTA] --> D
    D --> G[Protein and nucleotide searches]
    R[Two reference panels and taxonomy] --> G
    G --> H[Classify every transcript]
    H --> I[Primary calls supported at the chosen rank]
    H --> J[Coding, recovery and unresolved records]
    B --> K[Salmon per library]
    D --> K
    K --> M[Counts and effective lengths]
    L[Existing Salmon quant.sf files] --> M
    I --> N[Within-lineage DE if sample design permits]
    M --> N
    H --> O[HTML report and tables]
    J --> O
    N --> O
```

</details>

A FASTA alone is enough for classification. For expression tests, supply independent samples and either their paired reads or their Salmon estimates. You edit your sample sheet and command options. The standard workflows require no changes to Python, R or shell scripts.

## Install on Linux or macOS

1. Download the [release archive](https://github.com/st303118/CladeWeave/archive/refs/tags/v1.0.0-beta.1.zip) and extract it. Open a terminal in the extracted directory containing `install.sh` and `cladeweave`. If you use Git, run `git clone --branch v1.0.0-beta.1 https://github.com/st303118/CladeWeave.git`, then `cd CladeWeave`.
2. Allow 12 GB for installation, plus space for reads, reference databases and results. Choose a new installation directory outside the checkout. Use paths without spaces. On a cluster, work on a compute node with an internet connection and a location accessible to later jobs.
3. On Apple silicon use a native terminal. If `xcode-select -p` fails, install the Command Line Tools with `xcode-select --install` first. Intel Mac support is experimental. On Linux use x86_64 with glibc 2.28 or newer, curl, GNU tar, bzip2 and GNU coreutils.

```bash
bash install.sh "$HOME/cladeweave-env"
source "$HOME/cladeweave-env/activate.sh"
./cladeweave --version
./cladeweave check
```

Install once. In each new shell or batch script, return to the CladeWeave directory and repeat the `source` line. If a ZIP extraction lost the executable flag, run `chmod +x cladeweave`. [Installation details and troubleshooting](environment/README.md)

## First run

```bash
./cladeweave demo --out ../cw-demo
```

The demo generates six artificial paired libraries, assembles them, classifies the transcripts and tests two lineages. It includes its own reference files. Open `../cw-demo/results/report.html` in a browser. Compare the results with `../cw-demo/score/controls.tsv`, which links assembled transcripts to their known sources. The mixture has six planted changes per class. Some unchanged transcripts can also pass the statistical cutoff.

For a worked example with public FASTQ files, follow the [Arabidopsis and diatom instructions](VALIDATION.md#repeat-the-public-example).

## Prepare your project

Run the commands below from the CladeWeave directory. Keep your inputs outside it. Create only the files for your starting point. Each run needs a **new** output directory.

```bash
mkdir -p ../study/reads
cp examples/reads.csv ../study/reads.csv
cp examples/conditions.csv ../study/conditions.csv
```

```text
parent/
├── CladeWeave/                 run commands here
└── study/
    ├── reads.csv               for paired FASTQ files
    ├── reads/
    │   ├── C1_R1.fastq.gz
    │   ├── C1_R2.fastq.gz
    │   └── ...                 both mates for each remaining sample
    ├── transcripts.fa          if already assembled
    ├── conditions.csv          only for existing Salmon estimates
    ├── salmon/
    │   ├── C1/quant.sf
    │   └── ...                 one directory per sample
    ├── refs/                   created by the reference builder
    └── results/                created by your first analysis
```

### 1. Prepare the appropriate sheet

For paired reads, edit [reads.csv](examples/reads.csv). Replace the example labels, experimental units and filenames with your own. Keep the header and column order.

```csv
sample,condition,unit,R1,R2
C1,control,flask1,reads/C1_R1.fastq.gz,reads/C1_R2.fastq.gz
C2,control,flask2,reads/C2_R1.fastq.gz,reads/C2_R2.fastq.gz
C3,control,flask3,reads/C3_R1.fastq.gz,reads/C3_R2.fastq.gz
T1,treated,flask4,reads/T1_R1.fastq.gz,reads/T1_R2.fastq.gz
T2,treated,flask5,reads/T2_R1.fastq.gz,reads/T2_R2.fastq.gz
T3,treated,flask6,reads/T3_R1.fastq.gz,reads/T3_R2.fastq.gz
```

Paths in the sheet are relative to the sheet's directory. Absolute paths also work. Supply synchronized, inward-facing, four-line Phred+33 FASTQs, plain or gzip compressed. Combine technical lanes by mate in the same order before preparing the sheet. Each `unit` represents a separate biological sample.

For saved Salmon estimates, edit [conditions.csv](examples/conditions.csv) instead. Its only columns are `sample,condition`. Each sample must match the name of a directory under `salmon/`. All estimates must come from the exact transcript FASTA you provide. The importer checks identifiers and lengths. Equal lengths cannot establish identical sequence content.

Both sheet formats accept comma-separated `.csv` or tab-separated `.tsv` files. Use unquoted fields. Start labels with a letter or digit and use only letters, digits, dots, underscores and hyphens. Keep sample names unique even if case is ignored.

**The first condition is the baseline.** Here the model estimates treated relative to control. With a third condition, the model compares it with control as well. Each condition needs at least three independent samples. Use an appropriate external design for paired observations, repeated measures, batch effects or interactions. For classification alone, skip the sheet.

### 2. Prepare references

```bash
./cladeweave refs build --out ../study/refs
./cladeweave refs verify --refs ../study/refs
```

This downloads coding sequences from seven versioned NCBI assemblies. It creates two nested sets of nucleotide and protein FASTAs, a taxonomy and a record of the build. Reuse this folder across runs. The compact set is for testing and has limited taxonomic coverage. For a field study, select relevant relatives and competing organisms, then follow the [custom and offline reference guide](REFERENCES.md). Missing competitors can inflate support for a lineage.

### 3. Choose a mode and a rank

| Question | Options to use |
|---|---|
| Which lineages have support in this sample? | `--mode exploratory` (default). Omit target and taxid. |
| How does expression change in one prespecified group? | `--mode focal --target green_plants --rank class --taxid 3398` |
| Can I see the target and all eligible groups together? | Use `--mode both` with the same target, rank and taxid. The searches run once. |

Replace `green_plants` with an exact label from [lineages.tsv](lineages.tsv). Set `--taxid` to a taxon **at your chosen rank** within that broad group, using the same taxonomy as the panels. For example, the diatom test uses `--target stramenopiles --rank class --taxid 33849`. Choose genus, family, order, class (default) or phylum. A broad match can lack enough support for a finer assignment.

### 4. Check the strand for paired reads

Choose `RF` if read 1 is antisense to the RNA, `FR` if read 1 is sense, or `U` for an unstranded protocol. Check the library preparation record before using the RF examples below. If you have independently oriented coding sequences, you can also run the following check.

```bash
./cladeweave strand --samples ../study/reads.csv \
  --reference ../study/sense_cds.fa --out ../study/strand
```

Review the calls for every sample. Add `--orientation ../study/strand/orientation.json` to a read-based run to enforce agreement with the declared strand. Investigate conflicts or insufficient evidence before proceeding. [Strand details](RAW_READS.md#check-the-strand)

## Choose a starting point

Choose **one** of these commands. Replace paths, strand and lineage settings as appropriate. The examples share an output name so that the paths below work for any route. Choose a different `--out` for a second run.

### A. Paired reads, no assembly

```bash
./cladeweave run --samples ../study/reads.csv --strand RF \
  --refs ../study/refs --mode both --target green_plants --rank class --taxid 3398 \
  --threads 8 --workers 2 --memory 24 --out ../study/results
```

fastp cleans each library. Trinity builds one pooled transcriptome. Salmon quantifies each cleaned library against the full assembly. The same transcript IDs connect expression estimates to taxonomic assignments.

### B. Transcript FASTA only

```bash
./cladeweave run --fasta ../study/transcripts.fa --refs ../study/refs \
  --mode exploratory --threads 4 --out ../study/results
```

Supply an uncompressed nucleotide FASTA with unique identifiers before the first space of each header. This route produces classifications and a report without running expression models. A target-filtered FASTA cannot reveal sequences removed earlier.

### C. Existing transcriptome and paired reads

```bash
./cladeweave run --fasta ../study/transcripts.fa --samples ../study/reads.csv \
  --strand RF --refs ../study/refs --mode both --target green_plants \
  --rank class --taxid 3398 --threads 8 --workers 2 --out ../study/results
```

This runs read QC, trimming, Salmon, classification and DE. It skips Trinity. A genome FASTA with introns cannot substitute for a transcriptome.

### D. Transcriptome and existing Salmon results

```bash
./cladeweave run --fasta ../study/transcripts.fa --samples ../study/conditions.csv \
  --quant ../study/salmon --refs ../study/refs --mode exploratory \
  --rank class --threads 4 --out ../study/results
```

This imports counts and effective lengths from each `quant.sf`. Save these files with the FASTA and sample sheet. Fresh Salmon estimates can change some significance calls, even with the same reads. [See the comparison across platforms](VALIDATION.md#reproducing-a-model-fit).

### What to change

| Setting | Where to change it | When it matters |
|---|---|---|
| Samples, groups, baseline | Edit the appropriate CSV and put a baseline sample first | Expression analysis |
| Read quality | `--min-length` (default 40), `--clip-r1` and `--clip-r2` (default 0) | Clip 5′ bases only when the protocol or QC supports it |
| Compute resources | `--threads` (default 2), `--workers` (default 1) | Workers share the CPU budget. Keep workers ≤ threads ≤ allocated CPUs. |
| Assembly | `--memory` in GiB (default 8), `--kmer-min` (default 1), `--no-normalize` | Trinity only. Memory is a suggestion. Reserve extra memory for other processes. |
| Reference coverage | `--refs`, optionally `--taxonomy` for external panels | Point to your validated reference directories |
| Output | `--out` | Use a fresh, space-free path. Check disk space and file quota before assembly. |

For help, run `./cladeweave run --help` or `./cladeweave refs build --help`. On a cluster, submit the command in your own batch script. CladeWeave uses one node and does not submit jobs itself.

## Read the results

Open `../study/results/report.html` in a browser. The charts work offline. Keep the folder together so the links to source tables still work. A completed `run` writes `run.json` last. If a run stops, check the final error and the log for that step before trying again.

| Path under `results/` | What to inspect |
|---|---|
| `classification/summary/transcripts.tsv` | One row per input transcript, including coding, recovery and unresolved candidates |
| `analysis/ranks/assignments.tsv` | Competing evidence, rank-specific taxids and reasons for abstention |
| `assembly/qc.tsv` and `quant/quant.tsv` | Read retention and mapping by sample for read-based runs |
| `assembly/trinity_out.Trinity.fasta` | Final transcriptome if Trinity ran |
| `analysis/representation.tsv` | Estimated fragments per channel and lineage when quantification is available |
| `analysis/focal_report/summary.tsv` and `analysis/exploratory_report/summary.tsv` | Eligible, tested and significant counts for each fitted group and method |
| `analysis/MODE_report/paired.tsv` and `skipped.tsv` | Individual effects and adjusted P values, or groups skipped with reasons. Replace MODE with focal or exploratory. |
| `analysis/analysis.json` | Mode status, including absence of focal assignments |

Only primary calls supported at the chosen rank enter DE. A transcript needs at least 10 rounded estimated counts in as many libraries as the smallest condition contains. A lineage needs at least 20 eligible transcripts and at least 10 with positive counts in all samples. Skipped groups have no test result.

The primary test uses edgeR quasi-likelihood. DESeq2 Wald results show sensitivity to model choice. Positive log₂ fold changes indicate higher relative expression than the baseline. At adjusted *P* < 0.05, focal mode corrects within the selected taxon and exploratory mode across the fitted taxa, separately for each method and contrast. A call can therefore change between modes. These estimates describe expression within an assigned lineage. A shift in species composition can also affect them.

To make another copy of a report after moving a run, use a new filename.

```bash
./cladeweave report ../study/results --out ../study/results/review.html
```

## Additional workflows

- [Run individual steps, use checkpoints or assemble without DE](RAW_READS.md#checkpoints)
- [Reuse searches or examine species and strain evidence](CLASSIFY.md)
- [Set up custom panels and taxonomy](REFERENCES.md)
- [Inspect lineage models and compare ranks](LINEAGE_DE.md)
- [Use external annotations or run a small Python-only example](EXAMPLES.md)
- [Review the beta tests and their limitations](VALIDATION.md)

## Test both modes from an assembly

For a second installation test that skips Trinity and fastp, run `python3 -B examples/check_modes.py --out work/preassembled --threads 4`. It generates its own assembly and six libraries. [Expected results and other examples](EXAMPLES.md#test-both-modes-from-an-assembly)

## License

CladeWeave is available under the [MIT License](LICENSE). External software, reference databases and third-party datasets retain their own terms.
