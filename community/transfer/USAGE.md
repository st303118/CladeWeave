# Comparing reference panels

Use this comparison when the original panel has few relatives of a lineage of interest. The two searches share references, so their agreement does not count as two independent observations. The procedure retains the inputs and writes a separate table of candidates for review.

## Apply to a sample

Build the unmasked [extended panel](../README.md) first. The [source list](sources.tsv) identifies the public assemblies for the transfer test and the 14 additions. Only the rows marked `reference` enter the larger application panel. The test records remain separate. Supply your own preassembled nucleotide FASTA.

```sh
set -eu
R=../references
P=../application_panels
S=../assembly.fa
python community/transfer/fetch_transfer.py "$R/transfer"
python community/transfer/prepare.py "$R/transfer" "$R/extended" "$R" "$P" --production
for arm in base broad
do
  python search.py index --proteins "$P/$arm.faa" --out "$P/index_$arm" --threads 10
  python annotate.py --mode both --target Rhodophyta --threads 10 \
    --fasta "$S" --db "$P/index_$arm" --nucleotide "$P/$arm.fna" \
    --nodes "$R/nodes.dmp" --merged "$R/merged.dmp" --out "../run_$arm"
done
python transfer.py --base ../run_base --broad ../run_broad --out ../paired
python review_channels.py --base ../run_base --broad ../run_broad --comparison ../paired --out ../review
```

Choose the same mode for both searches. For a sample of unknown composition, set `--mode exploratory` and omit `--target Rhodophyta`. Use `--mode focal --target LABEL` for a single focal group. Match the label exactly to a row in the [group map](../../lineages.tsv). If using a previous run, verify that its input hashes and search settings match the smaller panel. Each application requires two matched searches, one for each panel. Never apply the masked benchmark references to study data.

Read `../review` first. Use the `primary_lineage` column for the expanded upper-tier profile. Only rows marked `primary` have a primary lineage. The `recovery_only.tsv.gz` table excludes every primary assignment. Its candidates require review and stay out of the primary totals. The full catalog also records every unresolved query and any conflict between panels. Use the channel column when counting lineages. The focal and exploratory summaries keep the channels separate.

The files in `../paired` report the separate sensitivity comparison against the earlier version.

* `decisions.tsv.gz` tracks the original tier, the calls from both searches and the decision for each transcript.
* `recovered.tsv.gz` contains only the lower-confidence candidates, with the top expanded alignment for review. The original evidence and competing subjects remain in the two run directories.
* `focal.tsv` and `exploratory.tsv` give transcript counts by channel. An unresolved call carries no lineage. A disagreement cannot change a transcript from one group to another.
* `transfer.json` binds the outputs to both original run records. No expression data are used in the decision.

## Repeat the public benchmark

Use the software directory and the same extended panel. The benchmark removes the source genera and matching sequences before building the indexes. It uses Rhodophyta as the focal group and checks that the exploratory assignments agree for every query.

```sh
set -eu
R=../references
python community/transfer/fetch_transfer.py "$R/transfer"
python community/transfer/replay.py --inputs "$R/transfer" --original "$R/extended" \
  --tax "$R" --out ../species_test --threads 10
```

The replay runs both searches in sequence. Running them on separate cores in parallel gives each arm its own index and working directory. Use the same input versions, Python 3.12.9, DIAMOND 2.2.9, minimap2 2.30 and ten threads per search for a close comparison. NCBI assembly versions are fixed. Updated taxonomies or UniProt releases may change the result. Check panel hashes, sequence counts and per-query predictions. Gzip timestamps can differ between runs.
