# Testing lineage calls on known eukaryotic sequences

The first test showed that a reviewed protein database alone missed almost all of the test red alga and diatom. We then compared that database with an expanded panel on a second, disjoint set of loci from the same four organisms. The expansion was chosen after the initial trial. Both panels used the same blinded queries, competitive scoring rules and software in the paired test.

| Paired test | Correct | Incorrect | Unresolved | Recall | Precision among calls |
|---|---:|---:|---:|---:|---:|
| Reviewed, complete CDS | 377 | 379 | 1,244 | 18.85% | 49.87% |
| Expanded, complete CDS | 1,083 | 96 | 821 | 54.15% | 91.86% |
| Reviewed, 180 nt | 234 | 157 | 1,609 | 11.70% | 59.85% |
| Expanded, 180 nt | 762 | 40 | 1,198 | 38.10% | 95.01% |

Each panel was tested with 500 loci per source. Expanded-panel recovery ranged from 31.4% for the red alga to 90.4% for the flowering plant on complete CDS. Only 73 of 500 red-algal fragments were correctly classified. The higher precision on short fragments comes with a large unresolved fraction. Both panels left all 2,000 shuffled controls unresolved.

The negatives test random sequence matches. They do not measure errors on real RNA from unknown organisms. These tests cannot establish accuracy on an entire phylum, gene functions, field samples or every non-model eukaryote. Do not interpret these percentages as probabilities that individual assignments are true.

## Data

The assemblies are [Cyanidioschyzon merolae](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000091205.1/), [Phaeodactylum tricornutum](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000150955.2/), [Schizosaccharomyces pombe](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000002945.2/) and [Arabidopsis thaliana](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001735.4/). One coding sequence per locus was sampled among unambiguous, complete standard-code CDS of 300–6,000 nt carrying NP or XP accessions. Each full CDS has a paired random in-frame fragment and a shuffled fragment. Strand was randomized. Headers were replaced with opaque IDs. NCBI assembly membership determines the broad source group.

We excluded all four query genera from the reference panels, dropped proteins lacking taxonomy, and removed exact full test proteins and every reference carrying an exact test fragment. The test checks recovery in the absence of the query genus. Close homologs from other genera are deliberately eligible. The initial test used 2,000 other loci and the reviewed panel alone. See the truth, challenge, confusion and prediction files in this directory. Precision is based on all predictions to a group, including false positives from other test groups. Empty precision means no calls to that group.

## Repeating the comparison

From the project root, place the public proteins and NCBI taxonomy from [the setup guide](../ANNOTATION.md) in a folder outside the software. The commands below assume one folder named ../references. They retrieve public sequence data only. The historical input digests are in input_sha256.json. Current database contents can differ. Supply an archived snapshot to reproduce a particular version.

```sh
set -e
R=../references
for ASM in GCF_000091205.1_ASM9120v1 GCF_000150955.2_ASM15095v2 GCF_000002945.2_ASM294v3 GCF_000001735.4_TAIR10.1; do
  prefix=$(printf '%s' "$ASM" | cut -c8-10)
  suffix=$(printf '%s' "$ASM" | cut -c11-13)
  url="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/$prefix/$suffix/$ASM"
  curl -fL "$url/md5checksums.txt" -o "$R/$ASM.md5"
  curl -fL "$url/${ASM}_cds_from_genomic.fna.gz" -o "$R/$ASM.cds.gz"
done
curl -fL 'https://rest.uniprot.org/uniprotkb/stream?query=%28proteome%3AUP000030680%20OR%20proteome%3AUP000823674%20OR%20proteome%3AUP000001449%20OR%20proteome%3AUP000012073%20OR%20proteome%3AUP000002311%29%20AND%20reviewed%3Afalse&format=fasta&compressed=true' -o "$R/related.faa.gz"
cat "$R/swissprot.faa.gz" "$R/related.faa.gz" > "$R/expanded.faa.gz"

python benchmarks/prepare.py --inputs "$R" --taxonomy "$R" \
  --previous-truth benchmarks/first_truth.tsv --out ../challenge
for arm in expanded reviewed; do
  D=../challenge
  P="$D/heldout.faa.gz"
  if [ "$arm" = reviewed ]; then
    P="$D/base.faa.gz"
    D="$D/baseline"
  fi
  python search.py index --proteins "$P" --out "$D/index"
  python annotate.py --db "$D/index" --fasta "$D/queries.fa" \
    --nodes "$R/nodes.dmp" --merged "$R/merged.dmp" --mode both \
    --target Rhodophyta --out "$D/calls"
  python benchmarks/score.py "$D" "$D/calls"
done
```

Omit the previous-truth option and use a fresh output path to prepare the first, reviewed-only challenge. The optional function identifiers are unnecessary for lineage scoring. The unreviewed query requested five proteomes. Only Galdieria, Chondrus, Thalassiosira and Brassica contributed records in this snapshot. The yeast proteome contributed no additional unreviewed records.
