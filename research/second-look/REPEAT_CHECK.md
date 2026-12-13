# Can a saved panel help on the next three requests?

## Development protocol · 12 December 2026

Use only the exposed HG002 chromosome 20 development window and its pinned
v5 evidence. This local diagnostic precedes the [independent trial](FIELD_TRIAL.md).
There is no team incumbent, participant, field holdout, artificial wait for
archive restoration or measurement of human effort.

Start after the same 10,000-position evidence extraction. Use three lists
chosen by position only. First take every hundredth position from offset 0,
then every tenth from offset 1, then every tenth from offset 2. At each site
request all three ALTs. Use the original and stricter rules on the first two
lists, then add the one-read stress screen to the third list. Ask for ordered
decisions only. Verify every row against direct reads, retaining failures and
unresolved work. A digest or correct pass total alone is insufficient.

Compare five local choices. Include a full fresh indexed traversal of requested
loci, fixed answers for the first two rules with a fresh fallback when
unsupported, full joint capture, selective capture at K=1, and a checked
Parquet representation of the same selective evidence. Charge each strategy
for its own post-extraction preparation. Store no request-specific answers
until that request. Run a warm, single-process Python session per strategy
with dependencies imported, single-threaded table operations, three rotations
of the five strategies and one request at a time. Begin each rotation with
fresh artifacts. Count source opens, stored bytes, verified completions,
elapsed preparation and elapsed time through reading and answering each list.
Charge input validation. Exclude interpreter start, generating the input lists,
independent adjudication and human-facing reports. The benchmark consumes
ordered decisions in memory. Use a 120-second timeout per strategy and
rotation. Stop at any wrong decision. No tuning on this result.

Advance a local speed hypothesis only if all three requests finish correctly
in every rotation and the median combined time including preparation is
at least 25% lower than every alternative. Otherwise retain the simplest
adequate workflow for the observed regime. No technical result substitutes
for the incumbent comparison or independent return visits.

## Result on the exposed development window

**The selective archive missed the speed target.** Parquet was faster on this
workload. It held the same selective evidence, including extra detail at
positions with at least one alternate observation. The portable gzip archive
took fewer bytes and supports verification with the Python standard library.
For a warm local service with a suitable checked columnar store, keep it.

| Strategy | Preparation (s) | Three requests (s) | Total (s) | Saved bytes | BAM opens during setup + review |
|---|---:|---:|---:|---:|---:|
| Checked Parquet | 0.262 | 0.051 | **0.313** | 116,058 | 1 + 0 |
| Selective archive | 0.294 | 0.191 | 0.485 | **74,042** | 1 + 0 |
| Full joint archive | 0.509 | 0.285 | 0.794 | 116,358 | 1 + 0 |
| Fixed decisions and fresh fallback | 0.348 | 0.530 | 0.878 | 730,001 | 1 + 1 |
| Fresh indexed reads | 0 | 1.118 | 1.118 | 0 | 0 + 3 |

Each time column is a separate median over three rotations on macOS 26.2
arm64. Every strategy in every rotation agreed with independent CIGAR
traversal on all 600, 6,000 and 9,000 ordered decisions (0, 4 and 9 passes).
There were no unresolved answers or timeouts. A first attempt was discarded
because the source inventory changed during the run. All rotations were
repeated with the same protocol and unchanged sources.

A [clean-source replay](hg002-repeat-replay.json) after the independent field
scorer changed reproduced every ordered answer and the same ranking. The
medians were 0.295 s for checked Parquet, 0.448 s for selective capture,
0.762 s for full joint, 0.825 s for fixed answers and 1.030 s for fresh reads.
Both runs used the same exposed specimen. This checks reproducibility only.

These are warm local Python timings from one known panel. An open includes
checking the BAM and index identities. No offline storage wait was added.
Both alternative stores use the same selective capture stream before archive
sealing. The fixed table is JSON indexed by position on this single contig.
It reopens reads for the entire last request. The Parquet comparator uses
typed columns, JSON for sparse joint cells, Zstandard, a whole-file SHA-256
check and a filtered read. Both use pins held in process. The portable archives
include manifests and revalidate every row. The stores differ in packaging
and verification work. A time difference here cannot isolate a codec effect
or forecast a team's turnaround.

## Reproduce on the pinned cache

Use the [driver](validate_repeat.py) and the **existing** local HG002
validation cache described in the [input protocol](../filter-sensitivity/PROTOCOL.md).
The cache root contains `prepared/` and `matrix/`. The driver checks the
[exact input pins](../filter-sensitivity/validate_hg002.py) before running.
A source download contains no such cache. Use the
[synthetic walkthrough](../../docs/start-here.md) without it.

In a separate Python 3.12 environment with binary wheels for Parquet,
Dataset and Zstandard support, run from the repository root.

```sh
python3.12 -m pip install --only-binary=:all: pysam==0.23.3 blake3==1.0.8 numpy==2.2.6 pyarrow==19.0.1
python3.12 research/second-look/validate_repeat.py "$CACHE" --out repeat.json
```

See [all 15 timings, counts, ordered digests and source identities](hg002-repeat.json).
The stored results describe the sources at measurement time. Repeat with the
same inputs when changing the implementation. For the field comparison, see
[registering consecutive requests](FIELD_TRIAL.md).
