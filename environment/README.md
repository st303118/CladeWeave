# Linux environment

[Install and activate](../README.md#install-on-linux) from a clean Bash shell. Use Linux x86_64 with glibc 2.28 or later. The installer uses the standard programs in `/usr/bin` and `/bin`. The test installation used 4.5 GB including the package cache. Allow 10 GB during setup, plus space for your analysis. Shared filesystems can take longer to unpack the many small package files.

Keep the installation in its original directory. The activation script sets paths for the current shell and limits nested numerical libraries to one thread. Open a fresh shell to leave the environment. On a cluster, use a persistent path if you plan to reuse it across jobs. A node's temporary disk is suitable for a single job.

## What gets installed

The two lock files specify exact conda-forge and Bioconda builds and their SHA-256 digests. The installer checks the locks, downloads and verifies micromamba 2.10.0, then installs the builds without resolving versions again.

| Component | Version used |
|---|---|
| Python, NumPy | 3.12.16, 2.5.5 |
| fastp, Trinity, Salmon | 1.3.6, 2.15.2, 1.10.3 |
| DIAMOND, minimap2 | 2.2.9, 2.30 |
| R, DESeq2, edgeR, statmod | 4.5.3, 1.50.2, 4.10.7, 1.5.2 |

Salmon 1.10.3 and fastp require different versions of libdeflate. Trinity's package also pulls in a newer Salmon. The activation script puts the separate 1.10.3 executable first for Trinity's transcript filter and CladeWeave's library quantification. Always source `activate.sh` at the top of the installation. Activating `stack` alone bypasses that selection.

Trinity's bundled ParaFly binary can process components serially even when you request several threads. The installer uses the pinned C++ compiler and the ParaFly source supplied with Trinity to build `bin/ParaFly.openmp` separately. The [paired-read commands](../RAW_READS.md#run) select that executable.

Two Bioconductor packages also download the versioned GO.db 3.22.0 and geneLenDataBase 1.46.0 archives during setup. Their package scripts check the downloads. The example workflows generate their own reference panels.

The installer leaves the source code in the checkout. Record the CladeWeave commit along with the two lock files and the versions of your reference panels.

## Check an installation

From the checkout, after activation, run

```bash
python3 -B environment/verify.py
python3 -B check_environment.py --raw
```

The first command compares installed package records with the locks, checks which executables and R libraries the shell uses and verifies the Salmon version. It also checks that two ParaFly workers run concurrently and that a restart skips both completed commands. The second loads NumPy and the R packages. For an end-to-end test, use the [FASTA example](../README.md#test-both-modes-from-an-assembly) or the [FASTQ example](../RAW_READS.md#test-the-paired-read-workflow).

If installation fails, check disk space, file quota and HTTPS access to `conda.anaconda.org`, `bioconductor.org` and its mirrors. The installer refuses to overwrite an existing directory. Use a fresh location for a retry. If verification fails after activation, check that you started in a clean shell and that your cluster modules have not changed PATH.
