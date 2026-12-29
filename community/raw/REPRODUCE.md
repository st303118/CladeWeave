# Paired-read test runs

Run from the software root. Use fresh destinations. The [environment and library layout](../../RAW_READS.md) describe the inputs. The two public studies exercise the path through Trinity. The artificial mixture supplies known changes and two distinct expression groups.

## Offline checks

```sh
python3 -B community/raw/verify.py
```

The verifier checks hashes and recounts the saved results, including the channels, assigned fragments, filter membership, multiple-testing adjustments and agreement between modes. For an independent numerical rerun with the recorded R packages, use the archived estimates and effective lengths.

```sh
python3 -B community/raw/refit.py --study plant --out plant_refit
python3 -B community/raw/refit.py --study diatom --out diatom_refit
```

These commands leave completed results in place.

## Controlled mixture

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B community/raw/fixture.py artificial
python3 -B raw_workflow.py run --sheet artificial/samples.tsv --strand RF \
  --panels artificial --taxonomy artificial --target green_plants --rank class \
  --taxid 9000011 --mode both --threads 16 --workers 2 --memory 20 \
  --no-normalize --out mixture_run
python3 -B community/raw/score_fixture.py artificial mixture_run mixture_score
```

To check the default assembly settings on the same reads, run the following commands. The archived run also specified the local ParaFly executable with `--dispatcher`.

```sh
python3 -B strand_check.py --sheet artificial/samples.tsv --reference artificial/base.fna --threads 4 --out mix_strand
python3 -B raw_workflow.py run --sheet artificial/samples.tsv --strand RF \
  --orientation mix_strand/orientation.json --panels artificial --taxonomy artificial \
  --target green_plants --rank class --taxid 9000011 --mode both \
  --threads 16 --workers 2 --memory 20 --out normalized_run
python3 -B community/raw/score_fixture.py artificial normalized_run normalized_score
```

The fixture contains six artificial libraries. The synthetic taxonomy uses invented IDs below two broad roots. Never combine these identifiers with NCBI taxids. The reference includes 36 of 38 expressed templates per lineage and two extra unexpressed templates per lineage in the expanded panel. In each lineage three transcripts have fourfold higher expected counts and three have fourfold lower expected counts in the second arm. Sampling varies by up to 20% per library and template. The control checks assembled sequences against unique 31-base segments of the templates, allowing either strand. It does not use classifier labels to determine truth.

## Public reads

Use the unmasked [deployment panel](../fine/REPRODUCE.md#build-references-for-new-data) and its matching [NCBI taxonomy](../field/REPRODUCE.md). The source panel and its extension must match the [checksums](../fine/evidence/deployment/panel.json). The trials used separate Slurm jobs for assembly, classification, quantification and analysis. The following loop runs them serially. Set the path to an installed, tested ParaFly with OpenMP support in DISPATCH to reproduce the optional dispatcher used on the cluster.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
B=community/raw
curl -fLsS https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/735/GCF_000001735.4_TAIR10.1/GCF_000001735.4_TAIR10.1_cds_from_genomic.fna.gz -o plant_cds.gz
curl -fLsS https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/150/955/GCF_000150955.2_ASM15095v2/GCF_000150955.2_ASM15095v2_cds_from_genomic.fna.gz -o diatom_cds.gz

for s in plant diatom
do
  if [ "$s" = plant ]
  then
    target=green_plants
    taxid=3398
  else
    target=stramenopiles
    taxid=33849
  fi
  python3 -B "$B/subset.py" "$B/$s.tsv" "${s}_reads" 18000 3
  python3 -B strand_check.py --sheet "${s}_reads/samples.tsv" --reference "${s}_cds.gz" \
    --threads 4 --out "${s}_dir"
  python3 -B raw_workflow.py assemble --sheet "${s}_reads/samples.tsv" --strand RF \
    --orientation "${s}_dir/orientation.json" --threads 32 --memory 40 --workers 4 \
    --kmer-min 3 --no-normalize --dispatcher "$DISPATCH" --out "${s}_assembly"
  python3 -B classify.py --fasta "${s}_assembly/trinity_out.Trinity.fasta" --panels panels \
    --taxonomy taxonomy --mode both --target "$target" --threads 20 --out "${s}_classification"
  python3 -B raw_workflow.py quantify --assembly "${s}_assembly" --threads 12 --workers 3 --out "${s}_quant"
  python3 -B raw_workflow.py analyze --assembly "${s}_assembly" --quant "${s}_quant" \
    --classification "${s}_classification" --mode both --target "$target" --rank class \
    --taxid "$taxid" --taxonomy taxonomy --workers 2 --out "${s}_analysis"
  python3 -B "$B/audit.py" "$s" "${s}_assembly" "${s}_quant" "${s}_classification" "${s}_analysis" "${s}_evidence"
done
```

Omit `--dispatcher "$DISPATCH"` for Trinity's native local scheduling. In each study, compare the read prefixes and uncompressed record hashes against [input evidence](evidence/inputs). The ENA full-file MD5 values are metadata. Only the first 3 MiB of each compressed mate were retrieved and checked. Assembly order, transcript boundaries and identifiers can vary between parallel runs. The saved expression tables use sequential identifiers in final FASTA order, shared across matrices and both testing families within a run.

The low-depth test uses a minimum k-mer count of three and disables assembly read normalization to reduce the number of small components. Neither option changes the input pairs for the later per-library quantification. These settings are specific to this test.
