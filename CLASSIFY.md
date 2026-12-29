# Profile a mixed assembly

Use a preassembled nucleotide FASTA with one distinct ID per transcript. The classifier reports broad lineage candidates in both modes. In focal mode a target changes the labels in the report. In exploratory mode all lineages are treated alike. Neither mode uses abundance to choose a lineage.

Check which relatives and competing groups are present before interpreting a match. The [first marine benchmark](community/field/README.md) had only 46 dinoflagellate proteins. The [expanded panel](community/coverage/REPRODUCE.md) adds paired coding and protein sequences from five dinoflagellates, two diatoms and two corals for validation. For new samples the deployment build also includes four reserved dinoflagellates. If close relatives may be missing, compare the standard profile with the [guarded calls](LINEAGE_DE.md#when-a-close-relative-may-be-missing).

The [new paired panel](community/fine/REPRODUCE.md#build-references-for-new-data) includes five additional green plant and algal assemblies. The [fine-rank comparison](LINEAGE_DE.md#compare-fine-rank-assignments) requires the two original panels and measured competitors.

## Run

For an installation test with artificial data, follow [the two-mode example](README.md#test-both-modes-from-an-assembly). For your own data, the command below produces taxonomic assignments. Continue with [the expression workflow](LINEAGE_DE.md) using abundance estimates from the same FASTA.

Use Python 3.9 or later with DIAMOND and minimap2 on the search path. The [validation](community/origin/README.md) lists the tested versions. Put the NCBI taxonomy files `nodes.dmp` and `merged.dmp` in the same directory. Provide two paired panels containing `base.faa`, `base.fna`, `broad.faa` and `broad.fna`. Each should include competing lineages. The broader panel should extend the first with distinct reference accessions. The two protein and two nucleotide files must differ. Use the [documented reference headers](COMMUNITY.md). Use an empty output path.

```sh
python3 classify.py --fasta transcripts.fa --panels panels --taxonomy taxonomy \
  --mode both --target Rhodophyta --threads 8 --out classification
```

For exploratory mode alone, use `--mode exploratory` and omit the target. For a single target report use `--mode focal --target Rhodophyta`. Targets must occur in [lineages.tsv](lineages.tsv). To supply custom lineage definitions, run [annotate.py](ANNOTATION.md) separately on the two reference panels with the same group file, then use `origin.py` as below.

## Read the output

Open `summary/transcripts.tsv`. A row with an unresolved lineage stays in the file. The default lineage comes from the expanded panel's supported or corroborated calls. In the validation files this column is called `expanded`. The experimental `primary` profile in the locked benchmark also includes coding-region candidates. We kept this distinction in the files so readers can reproduce the benchmark.

| Column | Interpretation |
|---|---|
| lineage | Broad taxonomic assignment used for default counts |
| coding_candidate | The translated alignment covers a predicted coding sequence even though the whole transcript did not pass |
| recovery_candidate | Separate lower-confidence evidence from the paired searches |
| species_candidate_taxid | A candidate supported by a separate species comparison, conditional on the supplied references |
| species_status | Reason a species was retained for review or left unassigned |
| candidate_genus | Genus of an initial candidate, retained when the species evidence is insufficient |
| exclusive_markers | Number of sampled 31-base segments found only in the candidate species within the panel |
| covered_thirds | Number of transcript thirds containing those markers |
| rival_markers | Sampled segments exclusive to a competing species |

The coding and recovery columns are disjoint from each other and from the default lineage calls. Use `summary/focal.tsv` or `summary/exploratory.tsv` for counts. The expanded annotation evidence, including matching proteins, is in `broad/evidence.tsv.gz`. Any match to a focal lineage is weaker evidence than agreement across competing hits. Do not infer a functional role or ecological association from the nearest reference alone.

## Optional species comparison

Supply `--anchor-reference anchors.fa --species species.tsv` together. Give each FASTA sequence a unique first word and a `taxid=NUMBER` field in its header. The tab-delimited species table requires one row per species with columns `taxid`, `genus`, `lineage`, `biosample` and `assembly`. Supply at least two species for each genus from separate reference samples. Verify the names and source metadata against the reference before running. The program checks table structure, reference membership and unique source IDs. It cannot establish that a reference is biologically independent of an unknown query.

An initial nucleotide candidate must agree with the default lineage and pass the alignment and competition checks in [origin.py](origin.py). The [species screen](specificity.py) requires a query of at least 300 nt, at least 99.8% identity and at least 95% query coverage. It samples nine nonoverlapping 31-base segments. Repeated and low-complexity segments do not count. At least four must occur only in the proposed species across the supplied panel, with at least one in each third of the query. An exclusive segment from a rival species blocks the call. The search checks both orientations. A sequence with ambiguous bases cannot pass.

A missing relative can share all nine segments. Treat a retained species as a candidate and verify panel coverage for the study. The intermediate profile/catalog.tsv preserves the earlier unscreened calls for comparison. Use **summary/transcripts.tsv** for screened output. No recovery or coding-only call enters the species screen. Automatic species-specific DE remains disabled. See the [missing-reference tests](community/relatives/README.md).

## Reuse completed searches

Both runs must use the same FASTA, mode, taxonomy and reporting groups. This command skips the optional species comparison.

```sh
python3 origin.py --base base_run --broad expanded_run --fasta transcripts.fa --out profile
python3 classify.py --profile profile --out summary
```

A profile alone cannot verify markers. To repeat the species check on an existing run, supply all four original inputs. This reuses the alignments and checks their identities before reporting any species.

```sh
python3 classify.py --profile classification/profile --fasta transcripts.fa \
  --saved-anchors classification/anchors --anchor-reference anchors.fa \
  --species species.tsv --out screened_again
```

The [reproduction guide](community/origin/REPRODUCE.md) explains the species comparison and expression simulations. Run the validation in a separate directory. Its benchmark scripts use labels from public source records and are unsuitable for inference on an unlabeled study.

## Compare two reference strains

This option is available in focal, exploratory and combined modes. Use it in place of the single species panel. The standard lineage summary stays unchanged. All species results are separate review files. Read the [missing-relative tests](community/strains/README.md) before applying a species label.

Create strain_panels/first and strain_panels/second. In each directory provide reference.fa and species.tsv. Use complete, unambiguous coding sequences in the standard genetic code, from ATG through a stop codon. Give every reference a unique first word and a taxid=NUMBER field. The tab-separated header must contain taxid, genus, lineage, biosample, assembly and strain. Include the same competing species in both panels, at least two per genus. Change the strain, BioSample, assembly and sequence collection for each species with an alternate strain. Repeat both the original metadata and sequences for species with one usable strain. At least one species needs an independent second strain. Check sample identities and exclude the query material from the reference sources.

The example assumes a saved profile for a labeled calibration mixture and a second profile for an independent mixture. The original FASTA for each profile is required. Use the same broad taxonomy and evidence settings in both runs.

```sh
python3 classify.py --profile calibration_run/profile --fasta calibration.fa \
  --strain-panels strain_panels --threads 8 --out comparison
python3 calibrate_strains.py train comparison/strains/first comparison/strains/second \
  comparison/strains/result labels.tsv policy --calibration-fasta calibration.fa \
  --holdout-fasta independent.fa
python3 classify.py --profile independent_run/profile --fasta independent.fa \
  --strain-panels strain_panels --strain-policy policy/policy.json \
  --threads 8 --out evaluated
```

For a new search, add --strain-panels and optionally --strain-policy to the first classification command on this page. Omit --profile in that case. The policy applies only to matching species panels and classifier code. It rejects a repeat of the calibration FASTA. Supply independent query samples and track shared loci separately. The optional overlap check removes exact sequence duplicates in either orientation from calibration.

Use one labels.tsv row per calibration query with fields `id`, `species` (taxon ID), `genus` and `region` (intact, partial or chimera). Include species missing from the panels. For each method the calibration requires at least 20 correct calls to a species, at least 200 absent congener queries and zero incorrect calls to that species. Inspect policy/calibration.tsv. These are benchmark criteria. Validate the rule on other labeled material from the intended community before applying it to unknown samples.

The uncalibrated diagnostic file is `strains/result/strain_candidates.tsv`. The calibrated table is `strains/calibrated/assignments.tsv`. Compare `checked_first` and `checked_multi` for the original and joint methods. A blank means the method withheld the species. The separate recovery_only column never contributes a species assignment. The benchmark's frozen policy belongs to the tested panels only.

For [lineage-level differential expression](LINEAGE_DE.md), retain both original search folders, their nucleotide alignments and the profile. Recovery candidates stay separate.
