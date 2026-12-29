# Replaying the archived benchmarks

Run this command from the repository root. It requires Python and the bundled files. Allow about 300 MB of temporary space for a clean checkout.

~~~sh
python3 -B check_release.py
~~~

The eight historical verifiers read the original analysis code, manifests, evidence and scores. Some compare the source of a fitted model against the file that generated the archived results. The [0.12.0-dev snapshots](0.12.0-dev) preserve the exact bytes of the lineage driver, R model, report, paired-read assembly, quantification and workflow drivers. The release check compares each snapshot to its SHA-256 value in the [original manifest](../community/raw/checksums.json) before using it in a temporary copy of the benchmark tree. All other files come from the checkout. The historical checksums and verification scripts run unchanged.

Use the release command above for the archived checks in older reproduction guides. Running a pinned verifier directly against the current drivers can give a source mismatch. The snapshots are for replay only. They predate the stricter sample and condition checks.

The last step applies the current code to the public plant and diatom sample sheets, count and effective-length matrices, assignments and saved tests. Run that step alone with the first command below. The second command runs both models again in focal and exploratory modes. It requires the [model environment](../environment/README.md#compare-public-refits) and a fresh output directory.

~~~sh
python3 -B community/raw/compare_platform.py --check-inputs
python3 -B community/raw/compare_platform.py --out public_refits
~~~

The refit comparison checks the original summary columns, model membership, effect signs and significance calls. It counts available P values separately for each method and contrast and checks both new denominators. The older `tested` field retains the primary count. Each differences table records values beyond a relative tolerance of 10⁻⁶ and an absolute tolerance of 10⁻¹². Numerical differences can occur across platforms even when calls agree.
