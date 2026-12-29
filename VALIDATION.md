# CladeWeave v1.0.0-beta validation

The installation check uses artificial sequences with known origins and expression changes. Two public studies exercise the paired-read, preassembled and expression workflows with real data. The two checks answer different questions.

## Repeat the public example

Activate the [installation](README.md#install-on-linux-or-macos). Use a fresh folder and a compute node with room for the assembly. The following example retrieves the first 18,000 read pairs per library from ENA. It uses the archived orientation check for these exact reads. A changed read file will fail that check.

```bash
mkdir -p ../cw-public
./cladeweave refs build --out ../cw-public/refs
python3 -B community/raw/subset.py community/raw/plant.tsv ../cw-public/plant_reads 18000 3
./cladeweave run --samples ../cw-public/plant_reads/samples.tsv --strand RF \
  --orientation community/raw/evidence/inputs/plant_orientation.json \
  --refs ../cw-public/refs --mode both --target green_plants --rank class --taxid 3398 \
  --kmer-min 3 --no-normalize --threads 8 --workers 2 --memory 24 --out ../cw-public/plant
```

For the diatom study, reuse the reference folder. Change `plant.tsv` to `diatom.tsv`, both occurrences of `plant_reads` to `diatom_reads`, `plant_orientation.json` to `diatom_orientation.json`, the target to `stramenopiles`, the taxid to `33849` and the output to `../cw-public/diatom`. Check [the library accessions and experimental conditions](community/raw/README.md). These small, ordered subsets are for testing software. They do not represent random draws from the studies.

For the beta comparison we held the assembly constant across platforms. We used the previously assembled public subsets from the [paired-read workflow](community/raw/REPRODUCE.md#public-reads) and reran trimming, quantification, both reference searches, classification, rank assignment, expression tests and reporting. To run this route after the example above, use the resulting FASTA.

```bash
./cladeweave run --samples ../cw-public/plant_reads/samples.tsv --strand RF \
  --orientation community/raw/evidence/inputs/plant_orientation.json \
  --refs ../cw-public/refs --mode both --target green_plants --rank class --taxid 3398 \
  --fasta ../cw-public/plant/assembly/trinity_out.Trinity.fasta \
  --threads 4 --out ../cw-public/plant-repeat
```

Parallel Trinity runs can produce different assemblies. The following SHA-256 values identify the two FASTAs used for the controlled platform comparison.

| Study | FASTA SHA-256 |
|---|---|
| [*Arabidopsis thaliana*, GSE339580](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339580) | `58d80bb65035328f2d87e1d196de5c06ff41033ce82645a679dfa8b26fc61877` |
| [*Phaeodactylum tricornutum*, GSE186035](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186035) | `a839703cd3e3f3b4e41873ffe9e1bff994d4a7f14e2055966e8ecfdb8162b569` |

## What to check

```bash
./cladeweave check
./cladeweave demo --out ../beta-mixture
python3 -B check_release.py --search-tools
```

The last command runs the current tests and replays eight [archived benchmarks](archive/README.md). Older benchmarks used different panel builds. Their expected counts belong to those runs. Use `./cladeweave --version` and the top-level `run.json` for the distribution version. Earlier component and evidence formats retain their own identifiers.

## Results on Apple silicon and Linux x86_64

All 185 software tests and the eight archive checks passed on each platform. The Mac used the previously installed locked environment. The Linux test installed a fresh environment in the compute allocation. The online and offline reference builds gave matching output hashes. The following comparisons used the seven-species compact panel.

**Artificial mixture.** Both platforms assembled all 76 templates and assigned the expected class to the 72 with reference sequences. The four absent from the panels remained unresolved. In focal mode both methods detected the six planted changes in the correct direction. Exploratory mode detected all 12. In each mode edgeR also called one unchanged transcript. DESeq2 made no extra calls. A single mixture cannot establish an empirical false discovery rate.

**Public read subsets.** Classification and rank tables matched byte for byte between systems. The two studies had only one estimable class each. Focal and exploratory results therefore agreed within each run. The compact panel includes both source species. These checks cannot estimate sensitivity for missing taxa or establish performance in highly diverse communities.

| Study | Libraries | Transcripts | Primary at broad rank | Assigned focal class | Tested per method | edgeR calls, Mac / Linux | DESeq2 calls, Mac / Linux |
|---|---:|---:|---:|---:|---:|---:|---:|
| Plant, salt vs control | 6 | 2,727 | 2,430 | 2,116 | 116 | 46 / 45 | 17 / 18 |
| Diatom, warm vs ambient | 8 | 2,540 | 1,690 | 1,479 | 76 | 17 / 18 | 15 / 17 |

The plant and diatom runs retained 107,948 and 142,619 pairs respectively, with 44,335 and 75,888 mapped. All three diatom recovery candidates stayed outside the expression tests. We checked each tested ID against the primary channel and taxon and recounted adjusted *P* values below 0.05.

### Reproducing a model fit

Separate Salmon runs on the two systems produced different effective lengths and some different estimated counts. Both systems tested the same transcripts. In the plant comparison, three edgeR calls and one DESeq2 call differed. In the diatom comparison, one edgeR call and two DESeq2 calls differed. None of the transcripts called significant by a method on either system reversed direction for that method.

The platform runs used different thread counts. Two additional single-thread runs per library on the Mac also differed with the same Salmon index and reads. Effective lengths changed for 1,433 of 2,727 transcripts in SRR39768121 and 1,240 of 2,540 in SRR16464594. These small data subsets provide a limited test of quantification variability.

With the **same saved Linux matrices** fitted on the Mac, every direction and significance decision agreed for both modes and models. The largest absolute difference in adjusted *P* was below 3 × 10⁻⁹. Reimporting each platform's saved plant estimates through the two-column CSV route reproduced its own exploratory DE table byte for byte.

Keep the FASTA, reference directory, sample sheet, `quant.sf` files, matrices and run records together. For a reanalysis, use [route D](README.md#d-transcriptome-and-existing-salmon-results). The installation tests use only a small fraction of the reads. Their expression counts should not be interpreted as conclusions about the original experiments.
