# Can we finish a revised review offline?

**Development finding · 12 December 2026.** For the five example screens I
would keep joint detail wherever at least one alternate observation was
present. On this sample it cost 187 bytes more than tailoring the archive to
the exact five policies. It also supports future changes within the permitted
family without knowing those particular thresholds at capture.

[Prespecified comparison and extensions](PROTOCOL.md) · [Exact counts, file hashes and environment](hg002-results.json) · [Independent observer](validate_panel.py)

These are historical results for the source hashes in the linked record.
Manifest sizes can change with producer metadata. For a later comparison
including checked Parquet, see [three repeat requests](REPEAT_CHECK.md).

## What was compared

The previously examined HG002 chromosome 20 window has 20 disjoint 500-base
BED targets, 10,000 measured positions, and 344,350 callable read-base
observations at base and mapping quality floors of 20. We compared five
[screening rules](policies.tsv) over all three possible non-reference bases
at each position. These are 150,000 decisions per strategy over the same
material. The BED selects positions from whole-genome data. This is one
specimen and no high-depth capture panel was tested.

| Retention strategy | Detailed positions | Observations there | Archive bytes | Unresolved decisions | Rows with exact revised or baseline counts |
|---|---:|---:|---:|---:|---:|
| All positions | 10,000 | 344,350 | 116,092 | 0 | 150,000 |
| At least 2 reads for any one ALT | 15 | 513 | 72,565 | 57 | 81,843 |
| Summaries alone | 0 | 0 | 72,076 | 58 | 81,744 |
| At least 1 read for any ALT, exploratory | 82 | 2,870 | 73,776 | 0 | 82,356 |
| Detail only where the five policies need it, exploratory | 58 | 2,058 | 73,589 | 0 | 82,266 |

All five plans matched their observed detail totals. The predictions for
unresolved decisions at each tested support threshold matched the observed
counts. Directed capture selected exactly the positions on the summary-only
remeasurement list. The independent observer found **zero wrong definite
decisions, zero incorrectly reported exact counts and zero unresolved
decisions inside the promised family**. The 57 unresolved under the
two-read strategy all came from a one-read question outside that family.

The K = 1 archive was 36.45% smaller than storing full joint detail everywhere
in this encoding. It cost 1,700 additional bytes over summaries alone.
File bytes include the gzip stream and manifest, exclude filesystem block
overhead and query products, and apply only to this version and dataset.
Counts, histograms and coordinates still occupy space at every position.
A reduction in detailed positions cannot be interpreted as a proportional
reduction in RAM, storage or time.

## How the science changes

| Policy | Passing ALTs | Gained vs first | Lost vs first | Interpretation |
|---|---:|---:|---:|---|
| Original | 15 | 0 | 0 | ≥2 ALT observations and ≥2% of callable depth |
| Stricter quality | 15 | 0 | 0 | Raising BQ to 30 and MAPQ to 40 left the selected set unchanged |
| Both strands | 14 | 0 | 1 | The policy changed depth, strand, support and fraction requirements together |
| Exclusion control | 0 | 0 | 15 | Extreme quality floors deliberately test rejection |
| One-read control | 43 | 28 | 0 | A deliberately different minimum support and fraction, alongside stricter quality |

The 28 gains do **not** estimate discoveries. Holding the one-read rule
fixed and changing only the quality floors loses 39 of its original 82
passes. None of these policies has a truth label here. The two-read quality
comparison yielded no reversals, so the [synthetic demo](README.md) and BAM
controls exercise changes in both directions. The aggregate results preserve
each comparison separately.

For K = 1 the optional focused report contained 215 data rows for 43 ALTs
across five policies, with all 29,957 consistently failing ALTs counted in
the totals. The four report files used 30,327 bytes versus 9,223,941 for
the complete table and its companion files. This is **output selection**.
The full table remains available. The observer independently filtered each
full table, compared every projected row, checked the complete policy totals
and matched the BED. The focused view still scans every position.

## What was checked and what remains open

The driver rechecks eight pinned files, named read groups, the complete
BED inventory and all original TSV fields. An independent direct CIGAR
traversal rebuilds joint cells from the BAM. Capture uses a distinct
coordinate adapter. Both paths use pysam/htslib, the same assignment of
reference bases and the same archived specimen. The driver removes its
temporary copies of the original inputs before querying the archive in a
new Python process without site packages. It compares each reported result
against the fresh traversal and checks the archive remained unchanged.

An earlier local iteration accepted an internally inconsistent, resealed
receipt on the summary-only path. The selected sample had no matching read
group. Both planning and capture now check that assignment and refuse
duplicate group IDs. [Regression tests](test_review.py) include the original
failure and a legitimate multiple-group neighbor. The full comparison was
repeated after repair. A self-consistent but untrusted receipt still cannot
establish who created it.

Base revision `2cb845e4f244f5651ed5859030a4894c207ec661` plus the local research
tree. The original TSV producer was `9b8e12f3b6e802d2103c5ebeb5ff89a08c8d85ce`.
Python 3.12.13, pysam 0.23.3, blake3 1.0.8, macOS 26.2 arm64. Use the exact
file hashes in the results JSON. To repeat with the matching local cache
and dependencies from the [quickstart](README.md), choose a fresh output.

```sh
python3 research/second-look/validate_panel.py \
  "$HOME/.cache/rosalind-validation/2026-09-18" --out my-replay.json
```

The driver does not acquire data. A different source, environment or
producer needs its own record. The size comparison covers the same
representation under different retention choices. It does not establish
an advantage over a fixed list of precomputed answers, other encodings,
other tools, a fresh indexed query, or retaining an existing BAM. No
end-to-end time or peak-memory claim, independent adoption, biological
benefit or clinical validity follows. The next comparison is specified in
[the scientific strategy](../../docs/scientific-strategy.md).
