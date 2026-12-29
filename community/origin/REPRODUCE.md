# Reproduce the cross-species and expression tests

Run from the software root on a compute node. Use separate directories for source data, the reference panel and output. Plan space for two sequence indexes, two search runs and up to 24 concurrent read files. The full test on Linux used DIAMOND 2.2.9, minimap2 2.30, Salmon 1.10.3, R 4.5.3, DESeq2 1.50.2, edgeR 4.10.7, limma 3.68.5 and statmod 1.5.2. Use Python 3.12 on Linux for the simulations and make the executables available on PATH. The R comparison uses the current quasi-likelihood implementation in edgeR 4. The test run used separate jobs. The replay commands run those stages in sequence.

The starting panel is the output of the [previous mixed community test](../mixtures/REPRODUCE.md). Retain its panel.json and both broad FASTA files. Provide the same NCBI taxonomic tree in the taxonomy directory. The public query, competitor and strain accession lists include download locations, BioSamples and taxon IDs. The download step checks the file checksums supplied by [NCBI Genomes](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genomeftp/). The MMETSP assembly contributes a distribution of transcript lengths only.

```sh
set -eu
C=community/origin
D=../origin_inputs
W=../origin_run
mkdir -p "$D"
curl -fsSL --range 0-8388607 --max-filesize 8388608 \
  https://zenodo.org/records/3247846/files/mmetsp_dib_trinity_zenodo.fasta.tar.gz -o "$D/length_prefix"
python community/mixtures/profile_input.py "$D/length_prefix" "$D/lengths.fa"
python "$C/replay.py" --inputs "$D/inputs" --lengths "$D/lengths.fa" --download \
  --previous ../mixed_test/panel --tax ../references --threads 12 --out "$W"
python "$C/followup.py" --out "$W" --threads 12
python classify.py --profile "$W/profile" --out "$W/summary"
```

The first replay command supports `--stage lineage` or `--stage expression`. For the latter, use the same arguments as before without `--download` and keep the existing lineage run. A changed upstream reference, taxonomy release, alignment order, random number implementation or Salmon optimization can affect results. Compare the input digests before interpreting differences. To repeat only the statistical audit on the distributed benchmark matrices, see [the audit instructions](#audit-from-saved-results).

## Lineage test

We drew 7,000 fragments from separate loci, with lengths sampled from MMETSP0492 and capped at transcript length. The 2,000 common, 3,000 rare and 2,000 target-absent records contained 1,000, 30 and zero red-algal fragments. The two red algae were *Gracilaria caudata* and *Galdieria yellowstonensis*. Neither represents all red-algal diversity. Two sources fall outside the lineage map. Excluding them from the error count would bias precision upward. Three *Skeletonema* genomes provided coding sequences only. Paired UTR controls were drawn only from annotated mRNA records.

The competing reference panel adds eight sources including *Guillardia theta*, *Capsaspora owczarzaki*, *Hydra viridissima* and *Daphnia pulex*. We removed all query species and descendants from both lineage panels. We screened out exact matches containing an entire query or reverse complement, and exact translated coding segments of at least 30 amino acids. The input audit checked all 8,695 source loci against two earlier tests. A separate scan checked the final panel and its baseline prefix. The published tables distinguish a test species from a reference species even when the genus is shared.

The coding test finds the longest complete ATG-to-stop open reading frame in six frames using the standard code. It requires at least 75 amino acids and a length at least 1.2 times the next candidate. All near-best protein alignments must agree on the lineage and fit the same frame and coding interval. Each top-scoring hit must cover at least 60% of the ORF and 35% of the protein, with at least 60 aligned residues, 50% identity and E ≤ 10⁻¹². Conflicts, reported organelle matches and earlier recovery calls block this addition. Truncated ORFs, ambiguous bases and alternative genetic codes limit this test.

The species analysis uses [four separate strain references](anchors.tsv), two per genus. It deliberately allows cross-strain matches within species. Each call requires an agreeing lineage, at least 200 aligned bases, 80% query coverage, 97% nucleotide identity, a defined mapping quality of at least 30 and no returned competing species scoring within 10% of the best. A separate sensitivity row excludes exact full-query matches to the best anchor. This test measures how much the reference panel supports a species candidate. Closely related species absent from the panel can still be misassigned.

## Expression experiments

These are simulated paired-end libraries from public transcripts. Each of four trials has six controls, six libraries with a threefold increase in *S. dohrnii*, six with the same increase plus changes in *S. costatum*, and six with the increase plus changes in the red algae instead. The latter two experiments share the first two groups. We varied library depth by up to 20%, sampled independent negative-binomial counts with dispersion 0.08 and drew baseline means between 30 and 240 on a log scale. One fifth of focal templates changed twofold or fourfold, equally often in each direction.

The complete index includes 1,200 labeled sequences plus 120 distinct *S. dohrnii* competitors chosen by alignment to *S. costatum*. Removing the 120 from the index keeps their simulated reads in the library. The first 72 libraries used both indexes. The 24 red-algal response libraries used the complete index. Salmon quantified paired reads of 100 bases per mate from 210–320-base fragments with simulated base substitutions near 0.3%, using the ISF library type and mapping validation. The simulations omit many features of environmental assemblies, including unsequenced organisms, isoform uncertainty, chimeras and condition-specific RNA degradation.

Each fit used a three-level condition term. We retained features with at least ten estimated fragments in six libraries, rounded estimated counts and used effective-length factors with median-ratio scaling within the specified group. DESeq2 used a mean dispersion trend to match the generator. The benchmark used Wald tests without independent filtering or automatic replacement and applied BH within each contrast at 0.05. The realized-count control used the simulated counts before mapping. The known-origin control used all true members, including those the classifier missed. Recovery never enters the classified sets.

After scoring, we separately challenged the 7,000-fragment mixture with 18 additional libraries using unstranded 75-base mates and 155–195-base fragments. Only *S. marinoi* increased threefold in the first contrast. The second contrast added 204 red-algal effects. These reuse the classification test transcripts and serve as a diagnostic. The eight mixed-community and simulation jobs used no study reads.

Two further model checks used simulated counts, fixed masks and no read-mapping error. Each compared a null contrast with a separate response contrast in the same three-condition model. The first ran DESeq2 in 100 trials per group. A new set of 100 trials per group compared Wald and robust edgeR quasi-likelihood tests on matched matrices and normalization offsets. The edgeR test used no abundance trend for these constant-dispersion simulations. These settings were chosen for this generator. A new biological study requires its own design and dispersion assessment.

## Audit from saved results

The release includes small public count matrices and labels in [audit](audit/). These commands reproduce the fitted benchmark tables without a sequence download. Run on Linux with the R dependencies above. Choose unused output directories.

```sh
set -eu
C="$(pwd)/community/origin"
B="$C/audit"
mkdir ../model_replay
cd ../model_replay
Rscript --vanilla "$C/benchmark.R" "$B/sim" "$B/red" "$B/blind_labels.tsv" de 4
python "$C/expression_metrics.py" "$B/sim" "$B/red" de "$C/results" diagnostics
mkdir stress
cp "$B"/stress/*.tsv stress/
(cd stress && Rscript --vanilla "$C/stress.R" fit)
python "$C/check_stress.py" de stress "$C/results" checked
Rscript --vanilla "$C/calibration.R" "$B/calibration_input.tsv" 4
Rscript --vanilla "$C/model_check.R" "$B/calibration_input.tsv" stress 4
python "$C/method_metrics.py" . stress paired_metrics
```

## Quick verification without reference downloads

From the repository root, run `python3 community/origin/verify.py`. It checks the distributed tables, recounts the lineage assignments and recovery candidates, and recalculates the expression summaries and BH adjustments from the saved fits. It requires only Python. Rerunning the model fits requires the R packages listed above.

The [Salmon manual](https://salmon.readthedocs.io/en/latest/salmon.html), [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) and [edgeR reference](https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf) describe the underlying methods. The settings in these tests and the pass criteria are specific to the benchmark.
