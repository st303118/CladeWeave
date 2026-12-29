# From paired reads to expression tests

[Open the validation report](report.html) · [Run the workflow](../../RAW_READS.md) · [Repeat the tests](REPRODUCE.md) · [Archived evidence](evidence)

## Controlled mixture

We generated six paired-end libraries from 76 artificial templates. Each lineage had three fourfold increases and three fourfold decreases. To check reference gaps we left two templates from each lineage out of both panels. Trinity recovered 76 contigs from 76 distinct templates. All 72 represented templates were assigned to the expected class. The other four remained unresolved and none entered the tests.

| Trinity normalization | Testing family | Eligible | Planted changes | edgeR QL, correct / extra | DESeq2 Wald, correct / extra |
|---|---|---:|---:|---:|---:|
| On | Focal class | 36 | 6 | 6 / 1 | 6 / 0 |
| On | Both classes | 72 | 12 | 12 / 0 | 12 / 0 |
| Off | Focal class | 36 | 6 | 6 / 2 | 6 / 0 |
| Off | Both classes | 72 | 12 | 12 / 1 | 12 / 0 |

A correct call had a BH-adjusted P value below 0.05 and the expected direction. Extra calls came from unchanged templates. The target class had the same raw results in both modes. The exploratory adjustment included both classes. The two runs used the same simulated reads and different assemblies. They provide one test case. Estimating false discovery rates requires repeated trials. See the results [with](evidence/normalized/controls.tsv) and [without](evidence/controls/controls.tsv) assembly normalization and [larger simulation study](../fine/README.md).

## Public studies

For each library we used the first 18,000 pairs from the deposited FASTQ files. These small, nonrandom subsets test the processing steps. They cannot establish biological reproducibility, full-depth power or the true organism of origin of every contig.

| Input | Independent units | Processed pairs | Pairs kept | RF among informative pairs |
|---|---:|---:|---:|---:|
| [Arabidopsis thaliana, GSE339580](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339580) | 3 control and 3 salt | 108,000 | 107,948 | 23,330 / 24,489 |
| [Phaeodactylum tricornutum, GSE186035](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186035) | 4 ambient and 4 warm | 144,000 | 142,619 | 45,893 / 47,758 |

The [plant libraries](plant.tsv) are wild-type Col-0 seedlings, including a 60-minute exposure to 200 mM NaCl. For the [diatom libraries](diatom.tsv) we took one technical run per independent culture, using the lower run accession. The deposit labels the warm samples 26 °C in the sample fields and 26.5 °C in the study description. We retained the group labels ambient and warm. The deposited diatom reads vary in length and may already have been processed.

Independent coding sequences supported RF in all 14 libraries. The [input records](evidence/inputs) include the pair counts, checksums and per-library orientation results. Each study uses its own pooled assembly. Neither study was used to set the rank thresholds. The deployment references can include the study taxa or close relatives. These trials do not replicate a missing-taxon experiment.

### Results from the two assemblies

| Measure | Plant | Diatom |
|---|---:|---:|
| Mapped pairs / retained pairs | 44,335 / 107,948 (41.1%) | 75,888 / 142,619 (53.2%) |
| Transcripts in the final assembly | 2,727 | 2,540 |
| Primary lineage calls | 2,405 | 2,030 |
| Coding candidates only | 16 | 9 |
| Recovery candidates only | 2 | 8 |
| Unresolved after review | 304 | 493 |
| Assigned to the focal class | 1,631 | 1,461 |
| Eligible for expression testing | 71 | 63 |
| edgeR QL calls | 26 | 14 |
| DESeq2 Wald calls | 15 | 13 |
| Significant in both, same direction | 15 | 13 |

Focal and exploratory profiles agreed on the lineage of every transcript in both panels. Changing modes changes how the software describes a lineage relative to the target. Coding candidates, recovery candidates and unresolved records are excluded from expression testing.

Only one class per study supplied enough features to fit a model. The two reporting modes therefore had the same adjustment family in each study. In the plant trial, 11 transcripts passed only the quasi-likelihood test. One did so in the diatom trial. These counts describe model behavior in shallow technical trials. They do not establish a salt or temperature response.

Inspect the [plant](evidence/plant/exploratory_summary.tsv) and [diatom](evidence/diatom/exploratory_summary.tsv) model summaries. Matrices and per-library estimates are in the corresponding evidence folders. The public runs used the original assembly driver before additional sample-name and input-change checks were introduced. The artificial normalized run used the updated driver. These checks leave the read processing and statistical methods unchanged.

We repeated both models from the packaged fragment estimates and effective lengths without repeating assembly or classification. All four expression tables matched byte for byte, with 142 rows per mode for the plant trial and 126 per mode for the diatom trial. Each eligible transcript contributes one row per method. The [refit record](evidence/refit.json) gives the file hashes and package versions.
