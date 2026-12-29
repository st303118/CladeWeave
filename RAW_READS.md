# Paired reads to lineage-level expression

Use this workflow for paired short reads from independent biological samples. It builds one reference across all conditions. If you already have an assembly, start with [classification](CLASSIFY.md) and [the expression workflow](LINEAGE_DE.md).

## Test the paired-read workflow

Start in the repository root on macOS or Linux. [Install and activate the pinned environment](README.md#install-on-linux-or-macos) or provide the [dependencies below](#prepare-the-inputs). Use a working path without spaces. This example generates its own six libraries, two reference panels and a small artificial taxonomy. It runs the same two modes as the [preassembled example](README.md#test-both-modes-from-an-assembly), this time starting with paired reads.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B check_environment.py --raw
python3 -B community/raw/fixture.py artificial
python3 -B strand_check.py --sheet artificial/samples.tsv --reference artificial/base.fna --threads 4 --out mix_strand
python3 -B raw_workflow.py run --sheet artificial/samples.tsv --strand RF \
  --orientation mix_strand/orientation.json --panels artificial --taxonomy artificial \
  --target green_plants --rank class --taxid 9000011 --mode both \
  --threads 2 --workers 1 --memory 2 \
  --dispatcher "$CLADEWEAVE_ENV/bin/ParaFly.openmp" --out normalized_run
python3 -B community/raw/score_fixture.py artificial normalized_run normalized_score
```

The installer builds and tests ParaFly with OpenMP so Trinity can assemble multiple components in parallel. For a manual installation, supply your own tested ParaFly path or omit `--dispatcher` to use Trinity's built-in scheduler. This small test uses two threads and processes one library at a time. The 2 GiB setting is a suggestion to Trinity, not a limit on total memory use. Use the RF strand and artificial taxon IDs only with the example data.

Compare `normalized_score/controls.tsv` and `normalized_score/controls.json` with the [control results](community/raw/README.md#controlled-mixture). Check the number of distinct templates and any missing templates. Inspect the two report directories under `normalized_run/analysis/`. Trinity can return contigs in a different order. The Apple silicon test recovered all 76 templates and all planted changes. In both modes, edgeR also called one unchanged template. DESeq2 had no extra calls. The archived table describes a separate Linux run.

## Prepare the inputs

Use a fresh directory on a file system with room for the pooled reads, the Trinity working files and two search indexes. Check the file-count quota as well as space. Use one compute node. The driver does not submit jobs or install dependencies.

The paired-read trials used fastp 1.3.6, Trinity 2.15.2 with its required tools and Salmon 1.10.3, DIAMOND 2.2.9, minimap2 2.30, Python 3.12 and R with DESeq2, edgeR and statmod. See the [expression dependencies](community/fine/REPRODUCE.md). Use the same Salmon executable throughout. Check that the programs are on your PATH. Limit nested numerical libraries to one thread.

Trinity 2.15.2 uses the first `python3` on PATH to polish its assemblies. That interpreter needs NumPy. Activating an empty Python environment over Trinity can hide NumPy and cause repeated component failures. Activate the complete Trinity environment, then run `python3 -B check_environment.py --raw` in the same shell as the workflow. If CladeWeave needs a different interpreter, invoke it by its full path while leaving Trinity's tools on PATH. The check also looks for Java and Perl and tries to load the R packages.

The tab-separated sample sheet has five columns in this order. Each row represents an independent experimental unit. Use plain or gzip-compressed, four-line Phred+33 FASTQs. Paths are relative to the sample sheet unless absolute.

```text
sample	condition	unit	R1	R2
C1	control	culture01	reads/C1_1.fq.gz	reads/C1_2.fq.gz
C2	control	culture02	reads/C2_1.fq.gz	reads/C2_2.fq.gz
C3	control	culture03	reads/C3_1.fq.gz	reads/C3_2.fq.gz
T1	treated	culture04	reads/T1_1.fq.gz	reads/T1_2.fq.gz
T2	treated	culture05	reads/T2_1.fq.gz	reads/T2_2.fq.gz
T3	treated	culture06	reads/T3_1.fq.gz	reads/T3_2.fq.gz
```

Combine technical lanes by mate in the same order before preparing the sheet. Keep labels simple, using letters, digits, hyphens, underscores and periods. Use an output path without spaces or shell metacharacters. The first condition is the baseline. The model compares every other condition to that baseline. Provide at least three independent units per condition. Repeated measures, pairing and batch effects require a different design. A unique sample name alone cannot establish independence.

For the two reference panels, see [panel files and taxonomy](CLASSIFY.md). Choose a rank and, for a focal analysis, an NCBI taxid at that rank inside the named broad lineage. The example uses class 3398 within green plants. Use a rank you have reason to trust for the available references. An absent close relative can cause incorrect fine-rank assignments.

## Check the strand

Use the library protocol to specify the orientation. For paired sequences, RF means that read 1 is antisense to the RNA, FR means that it is sense, and U means unstranded. The corresponding Salmon settings are ISR, ISF and IU. The workflow assumes inward-facing pairs.

If you have an independent set of sense-oriented coding sequences, check the declaration. Give minimap2 a FASTA of coding sequences rather than an unstranded genome or an unoriented assembly.

```sh
python3 -B strand_check.py --sheet samples.tsv --reference coding.fa.gz --threads 4 --out strand
```

The check examines up to 20,000 pairs per library. Both reads must have a single qualifying alignment on opposite strands of the same coding sequence, with mapping quality ≥20, length ≥60 bases and identity ≥95%. The check requires 100 such pairs per library. A directional call needs at least 90% agreement. A forward fraction of 35–65% is compatible with U. Intermediate or insufficient evidence stops a run supplied with this check. Inspect each library before pooling. In a mixed sample this check reflects only the RNA represented by the coding reference.

## Run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B raw_workflow.py run --sheet samples.tsv --strand RF \
  --orientation strand/orientation.json --panels panels --taxonomy taxonomy \
  --mode both --target green_plants --rank class --taxid 3398 \
  --threads 16 --workers 2 --memory 40 \
  --dispatcher "$CLADEWEAVE_ENV/bin/ParaFly.openmp" --out run01
```

Use `--mode exploratory` without `--target` or `--taxid` for an unknown community. Use `--mode focal` for the selected lineage alone. Both modes share the same pooled assembly, search evidence, full-reference quantifications and rank assignments. When no independent coding reference exists, omit `--orientation` and supply the documented library type. The receipt will record that it was declared.

`--threads` sets the CPU budget. `--workers` limits simultaneous libraries or model fits. `--memory` is Trinity's memory suggestion in GiB. Allocate additional memory for other programs and the search indexes. Resource needs depend on library size and diversity. All workers run on the allocated node.

## Checkpoints

The same workflow can be split across jobs. Start classification and quantification after the assembly succeeds. Start analysis after both branches succeed. Use a new destination for each command. The conditional gates for strand, metadata, reference identity and recovery apply to the staged run too.

```sh
python3 -B raw_workflow.py assemble --sheet samples.tsv --strand RF \
  --orientation strand/orientation.json --threads 16 --workers 2 --memory 40 \
  --dispatcher "$CLADEWEAVE_ENV/bin/ParaFly.openmp" --out assembly
python3 -B raw_workflow.py quantify --assembly assembly --out quant --threads 16 --workers 2
python3 -B classify.py --fasta assembly/trinity_out.Trinity.fasta --panels panels \
  --taxonomy taxonomy --mode both --target green_plants --threads 16 --out classification
python3 -B raw_workflow.py analyze --assembly assembly --quant quant --classification classification \
  --mode both --target green_plants --rank class --taxid 3398 --taxonomy taxonomy --out analysis
```

Only reuse completed stages from the same software build. Keep the entire assembly directory through validation. An interrupted stage can leave diagnostic files. A directory without a completion record cannot serve as a checkpoint.

## Read the output

| Path | What to check |
|---|---|
| `assembly/qc.tsv` and `assembly/qc/<sample>/fastp.html` | Pair loss, adapters, quality and length before and after trimming |
| `assembly/assembly.json` | Strand evidence, source hashes, Trinity command, unfiltered and final transcript totals |
| `classification/summary/transcripts.tsv` | Broad calls, separate recovery and coding candidates, unresolved records |
| `quant/quant.tsv` | Pairs retained and mapped, declared library type and observed compatibility |
| `analysis/representation.tsv` | Estimated fragments by library, evidence category, broad group and rank taxid |
| `analysis/ranks/assignments.tsv` | Rank calls and reasons for abstaining |
| `analysis/analysis.json` | Completed models, skipped groups, matching target tests across modes and file hashes |
| `analysis/focal_report/` and `analysis/exploratory_report/` | Summary, paired results and skipped groups when those analyses ran |

fastp detects paired adapters and retains complete pairs with a minimum length of 40 nt by default. No fixed bases are removed unless you specify `--clip-r1` or `--clip-r2`. The pipeline verifies each retained pair against the original reads. The per-library mapping in `ids.tsv.gz` links rewritten fragment names to input identifiers.

Trinity pools the cleaned pairs and uses its native normalization and final transcript filter by default. Its internal Salmon run is separate from the library estimates. Each library is quantified from all retained pairs against the full filtered assembly, including unresolved sequences. Salmon keeps duplicate targets and uses mapping validation and sequence-bias correction. Estimated fragments can be fractional. Review unusually low mapping or strand compatibility before interpreting the results.

Only primary transcripts assigned at the selected rank enter the models. Coding-only, recovery-only and unresolved transcripts remain in the catalogs. The [lineage model](LINEAGE_DE.md) tests relative transcript abundance within each group. A change can reflect a shift in the species represented within a lineage. The exploratory report adjusts across fitted groups within each contrast and method. The focal report adjusts within the chosen group. The paired check compares the underlying fits before those adjustments. No target assignments or too few eligible transcripts lead to explicit skips.

See the [paired-read validation](community/raw/README.md) for two public inputs and a controlled installation test.
