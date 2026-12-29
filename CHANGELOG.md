# Development history

## 1.0.0-beta.1

Released CladeWeave under the [MIT License](LICENSE). The analysis code and validation results are unchanged from 1.0.0-beta.

## 1.0.0-beta

- Added one command for paired reads, preassembled FASTAs and imported Salmon estimates. Added [CSV templates and worked commands](README.md#prepare-your-project).
- Added a [reference builder](REFERENCES.md) with online and offline inputs and checks for two nested panels.
- Added offline HTML summaries of classifications, library QC, expression estimates and model comparisons.
- Tightened sample, duplicate-input and condition checks. Reports now show the tested denominator for each model. [Archived benchmarks](archive/README.md) retain their original source checks.
- [Validation results](VALIDATION.md) cover the two modes on Linux and macOS.

## 0.12.0-dev

Added a [Linux and macOS installer](README.md#install-on-linux-or-macos) and package locks for both modes, including the paired-read workflow. The Mac installer checks threaded Perl database access and builds a parallel Trinity dispatcher with Apple’s compiler.

Added [paired-read processing](RAW_READS.md) from FASTQ to expression reports, a strand check against independent coding sequences, checkpoints for cluster jobs and [paired-read validation](community/raw/README.md). Only primary assignments at the selected rank enter expression tests.

## 0.11.0-dev

- Added a [fine-rank comparison](LINEAGE_DE.md#compare-fine-rank-assignments) with paired reference checks, per-transcript decisions and separate recovery records. The standard rule remains available. The new rule is experimental.
- Added five assemblies to the deployment panel. Reserved taxa stay out of the benchmark. See [reference setup](community/fine/REPRODUCE.md#build-references-for-new-data).
- Rechecked both modes on two independent RNA-seq studies and four control species. The [report](community/fine/report.html) breaks down gains, losses and mistakes by source.
- Added [paired model summaries and a diagnostic refit](LINEAGE_DE.md#report-the-results). The new summary defaults to robust edgeR quasi-likelihood because the mean-fit Wald test showed excess false discoveries in simulations with heterogeneous dispersion. The original fit engine, earlier primary analyses and significance cutoff are unchanged.
- Added a single offline command to check the archived benchmark results.

## 0.10.0-dev

Expanded the marine reference set and added a conservative rank filter. The [coral and dinoflagellate study](community/coverage/README.md) tested reference omissions and relative expression.

## 0.9.0-dev

Introduced [rank-level expression analysis](LINEAGE_DE.md) and [controls with known composition and expression changes](community/lineage/README.md). Subsequent field comparisons tested how missing references affect assignments.
