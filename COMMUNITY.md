# Classification with protein and nucleotide evidence

Use an unfiltered transcript FASTA with unique IDs. Both strands are searched. The translated search uses the standard genetic code. No read files or sample labels are needed for classification. The program does not change the input FASTA or perform expression tests.

## Setup

From the software directory, install Python, DIAMOND and minimap2 in one environment.

```sh
conda create -n envrna --override-channels -c conda-forge -c bioconda python=3.11 diamond=2.2.9 minimap2=2.30
conda activate envrna
python -B -m unittest discover -s tests -v
```

Follow the [reference download steps](ANNOTATION.md) for UniProtKB, the optional function links, and NCBI nodes and merged names. The [public comparison](community/README.md) shows how to create the expanded UniProt and RefSeq panels. For a different study include related and competing lineages. Keep the reference snapshot and checksums. The panel used in our tests has limited coverage outside the groups sampled.

Build a protein index once. The nucleotide file contains transcripts or coding sequences. Supply both files from the same panel release.

```sh
R=../references
python search.py index --proteins "$R/panel/panel.faa" --out "$R/index_combined"
python annotate.py --fasta ../assembly.fa --db "$R/index_combined" \
  --nucleotide "$R/panel/panel.fna" --nodes "$R/nodes.dmp" --merged "$R/merged.dmp" \
  --functions "$R/functions.tsv.gz" --mode both --target Rhodophyta \
  --threads 4 --out ../combined_run
```

For exploratory mode omit `--target` and use `--mode exploratory`. For focal mode use `--mode focal --target LABEL`. Both modes use the same decision rules. The focal label only changes the reporting. The [group map](lineages.tsv) accepts disjoint NCBI clades. Add or subdivide groups using `--groups`. Check organism coverage before interpreting an empty focal profile.

For a custom panel use UniProt FASTA headers or the RefSeq and GenBank headers written by the [panel builder](community/transfer/USAGE.md). Supply one primary accession per protein. For nucleotides use unique IDs followed by a positive NCBI taxonomy ID, e.g. `>XM_123456.1 taxid=2769`. The current single-index workflow limits nucleotide references to 3.9 billion bases and requires at least two mapped groups. It is intended for selected references. It does not search all of NCBI nt or NR.

Add previously estimated fragment counts with [the abundance option](ANNOTATION.md). Supply `--fasta-sha256` from the quantification run. Expression does not influence lineage assignment. To reuse both searches, add `--matches ../combined_run/search --nt-matches ../combined_run/nucleotide` and choose a fresh output folder. The same FASTA, reference index, nucleotide reference and search settings are required. Older protein-only runs remain usable.

## Read the output

Start with `index.html`. The two upper tiers contribute to each lineage in the profile. Tentative assignments and records without a defensible label count toward the unresolved total. The tier table separates them.

| Tier | Evidence |
|---|---|
| Corroborated | Both searches give strong support for one group over overlapping query regions. No organelle keyword is flagged in the near-best protein names. |
| Supported | The sources agree over overlapping regions or one source passes its stronger threshold without a competing label. |
| Tentative | A single source passes only the original threshold, or the two sources support the same group over different regions. |
| Unresolved | No qualifying evidence, conflicting groups, truncated competitor reporting or an unclassifiable competitor. |

Both searches may recover the same gene from the same organism. Agreement does not establish independent replication. The tiers are ordinal. The software assigns neither species identity nor a numerical probability of origin.

The full evidence table retains the candidate, tier, decision reason, protein and nucleotide calls, accession, alignment quality, protein description and optional functional links. Within each profile, `catalog.tsv.gz` also records the reported lineage and its role. `target_matches.tsv` includes focal evidence even when the call failed. Consult `subjects.tsv.gz` and the nucleotide alignment and ID files before interpreting conflicts. Raw nucleotide coordinates in PAF are zero-based, half-open. The combined table uses one-based, inclusive coordinates and a separate nucleotide strand. The protein-only table remains available as `protein_evidence.tsv.gz`. Keep the search folders if they were supplied separately.

## Decision rules

The [protein search](ANNOTATION.md) requires at least 30 aligned amino acids and 50% query coverage. All near-best hits must fall in the same group. Strong evidence requires 60 aligned amino acids, 60% query coverage and 50% amino acid identity. With support from two or more genera the identity minimum is 40%.

[Minimap2](https://lh3.github.io/minimap2/minimap2.html) reports base-level alignments and a record for each unmapped query. We rank by alignment score. We retain competitors within 10% of the highest score and any substantial local match spanning at least 100 query bases at 80% identity and score ≥100. The leading hit must meet those minima and cover 50% of the query. Strong nucleotide evidence requires 150 query bases, 85% identity and 65% coverage. Identity is the PAF matching-base count divided by alignment block length. We withhold a call at 101 or more alignments. This heuristic search may miss divergent homologs.

Different group labels across the searches or in a competitor window block assignment. A conflicting partial match also blocks a stronger single-source call. Two qualifying alignments must overlap by at least half the shorter query interval for joint support. An organelle keyword caps a joint call at supported. It cannot establish the compartment. See [confidence.py](confidence.py) for edge cases.

No automatic exclusion or DE analysis follows. In particular, a sample with no reported focal hits may still contain that lineage. Compare a related held-out organism and a target-absent mixture before using a panel in a new study.

For sparsely represented taxa, [compare the optional recovery profile](SENSITIVITY.md) before interpreting unresolved counts.
