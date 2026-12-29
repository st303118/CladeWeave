# Installation notes

[Install and activate](../README.md#install-on-linux-or-macos) from the repository root. The installer selects packages for the current operating system and processor. Use a native terminal on Apple silicon. Running the Intel build through Rosetta is unsupported.

Keep the installation in its original directory. The activation script sets paths for the current shell and limits nested numerical libraries to one thread. Open a fresh shell to leave the environment. On a cluster, use a persistent path if you plan to reuse it across jobs. A node's temporary disk is suitable for a single job.

## What gets installed

Each platform’s two lock files specify exact conda-forge and Bioconda builds and their SHA-256 digests. The installer checks the locks, downloads and verifies micromamba 2.10.0, then installs the builds without resolving versions again.

| Component | Linux x86_64 | Apple silicon | Intel Mac (experimental) |
|---|---|---|---|
| Python, NumPy | 3.12.16, 2.5.5 | 3.12.15, 2.5.5 | 3.12.15, 1.26.4 |
| DIAMOND | 2.2.9 | 2.2.9 | 2.2.6 |

All three installations use fastp 1.3.6, Trinity 2.15.2, Salmon 1.10.3, minimap2 2.30, R 4.5.3, DESeq2 1.50.2, edgeR 4.10.7 and statmod 1.5.2 for the workflow.

Use the top-level `activate.sh` so that each tool sees the correct libraries. On Linux, the installer keeps Salmon separate from the main stack because fastp requires a different libdeflate. On macOS, Trinity and Salmon share the `assembly` directory. The `models` directory supplies fastp, the search tools and the R packages used for expression analysis. The Apple silicon environment uses the DB_File module bundled with Perl.

The installer builds `bin/ParaFly.openmp` from Trinity's bundled source. Linux uses the locked C++ compiler. On macOS, Apple Clang links against the locked OpenMP library. A separate copy of the launcher uses `posix_spawn` to let workers run shell commands concurrently and preserves each command’s exit status. The [paired-read commands](../RAW_READS.md#run) select this build.

Some Bioconductor packages retrieve data archives during setup. Each platform’s lock records which data packages are installed. The example workflows generate their own reference panels.

The installer leaves the source code in the checkout. Record the CladeWeave commit along with the two lock files and the versions of your reference panels.

## Check an installation

From the checkout, after activation, run

```bash
python3 -B environment/verify.py
python3 -B check_environment.py --raw
```

The first command compares installed package records with the locks, checks which executables and R libraries the shell uses and verifies the Salmon version. On macOS, it tests threaded Perl database access. It also checks that two ParaFly workers run concurrently and that a restart skips both completed commands. The second loads NumPy and the R packages. For an end-to-end test, use the [FASTA example](../README.md#test-both-modes-from-an-assembly) or the [FASTQ example](../RAW_READS.md#test-the-paired-read-workflow).

If installation fails, check disk space, file quota and HTTPS access to `conda.anaconda.org`, `bioconductor.org` and its mirrors. The installer refuses to overwrite an existing directory. Use a fresh location for a retry. If verification fails after activation, check that you started in a clean shell and that your cluster modules have not changed PATH.

## Compare public refits

The [archived refit](../community/raw/REPRODUCE.md#offline-checks) stops at the first value that differs from the Linux results beyond its numerical tolerance. On the Apple silicon test machine, 10 of 71 plant transcripts had edgeR P values or adjusted P values outside that tolerance. The largest absolute difference was below 4 × 10⁻⁷. All effect directions and significance calls agreed in both studies and modes. To inspect both studies in full, use a fresh directory.

```sh
python3 -B community/raw/compare_platform.py --out public_refits
```

This command refits the saved plant and diatom matrices in both modes. It stops if group eligibility, tested transcripts, effect directions or significance calls change. Each `*_differences.tsv` lists values outside the original tolerance (relative 1e-6, absolute 1e-12). A nonempty table indicates a numerical discrepancy even when the calls agree. No reads are downloaded or reassembled.
