# S05 · Scheduling Second Look capture

When many consecutive positions need detailed counts, Rosalind can fetch each
run together. For isolated sites the ordinary per-position path is simpler.
This experiment starts from a verified TSV and its original named-sample
indexed BAM. The retained observations and the reviewed questions stay the
same when you change the schedule. [Choose what to retain](README.md) first.

```sh
tool=research/second-look
python3 "$tool/schedules.py" panel.tsv --bam sample.bam --retain-alt 0 \
  --schedule auto --tile-loci 256 --max-cells 16384 --max-fetches 1000000 \
  --out sample.archive
python3 "$tool/review.py" verify sample.archive
python3 "$tool/review.py" compare sample.archive --policies "$tool/policies.tsv" \
  --require-complete --out sample.review
```

Use the same receipt, descriptor and policy options as `review.py pack`.
This driver always requires a BAM and checks the BAM and index before and
after capture. The JSON on stdout records the actual work and archive hash.
Preserve that hash separately for the reader's `--expect` check.

| Mode | Selection and cost |
|---|---|
| `replay` | One indexed fetch and one joint counter per detailed position. Reads crossing many positions can be visited repeatedly. |
| `tile` | One fetch per bounded run. Accumulate a counter per selected position and emit in original order. |
| `auto` | Tile contiguous batches of at least eight selected positions and replay shorter batches. When the fetch limit is below the original locus count, tile even pairs to conserve fetches. |

The planner ends a batch at a contig change, a gap, an unselected row or
either resource limit. It buffers up to `--tile-loci` selected rows plus one
lookahead. A cell is a distinct base, strand, BQ and MAPQ combination at one
position. The reservation for each locus is the smaller of callable depth and
the product of occupied base/strand, BQ and MAPQ bin counts. Each distinct key
needs an observation and a member of each set. Before inserting each new
key the executor checks the remaining reservation. `peak_cells` counts live
joint keys and `peak_reserved` records the largest admitted reservation.
`peak_loci` gives the widest single fetch in bases.

If one locus needs a larger reservation, exit 2 names the position and minimum
cell budget for it. Increase `--max-cells` and retry. If `--max-fetches` runs
out, permit more visits or use a wider tile. Either refusal can occur after
earlier work. The staging directory is discarded, and no completed archive is
published. Rerun with a fresh destination. Reducing a resource budget never
turns a requested measurement into a summary.

These are logical limits. Extra memory includes Python object overhead,
histograms, contig inventory, receipt and decoder state, a read's positions,
and one row of sorted cells during serialization. No process RAM ceiling is
enforced. Across the selected intervals each schedule visits the alignments
overlapping each fetch and traverses at most the query length of each eligible
visit. Emission sorts populated cells within each position. File hashes and
verification still cover full inputs and the full staged archive, respectively.

## Development check fixed before measuring

Use the exposed HG002 example from [the panel check](RESULTS.md) with its original
TSV, receipt, BAM, index and Python dependencies. Compare whole capture commands
for K = 0 (dense) and K = 1 (sparse). Keep the original compressed payload bytes
from the independently checked study as the oracle. All schedules must produce
that payload and the same manifest as each other. All output is local.

Run three sequential rotations of replay, tile and auto per K in a warmed
filesystem cache. No parameter search. Use 256 consecutive selected positions
and 16,384 joint cells at most per batch. Auto will only tile on runs of at least
eight admitted positions. For this development check, look for at least 20%
lower median total capture time on dense input versus bounded replay, no more
than 10% higher median on sparse input, and zero incorrect completions. This is
a reason to investigate further, not a promotion gate. Measure through validation
and publication, excluding fixture setup and audit readback. Stop at a failed
comparison or 90 seconds per command. Also run an expected resource refusal.
Use a fresh process per invocation. This specimen is familiar development data.
There is no independent confirmation or throughput claim.

The first 18 runs passed the byte check. Median dense auto and replay times
were 0.541 and 5.208 seconds, sparse 0.330 and 0.328 seconds. A second
repeat added OS disk-read telemetry and refusal probes for all schedules.
It also conserves fetches on short runs when the fetch limit falls below
the source locus count. This exception does not apply to the timed workload.
Its dense auto and replay medians were 0.560 and 5.429 seconds and sparse medians were 0.341 and 0.337 seconds. After tightening input checks, the integration run below used the same thresholds and rotation without retuning.

## Observed on the development window

On 12 December 2026, **use tiles for the tested dense job**. Auto reduced the
median from 5.587 to 0.567 seconds. The sparse job had no demonstrated gain.
There, replay remained the simpler choice. Auto met both development triggers.
The eight-position heuristic has only been timed on dense and isolated sites.
Its crossover on intermediate runs is unknown.

[All timing samples, source hashes and frozen inputs](hg002-schedules.json)
cover base `2cb845e4` plus the named local Python sources. The host had an
Apple M4 Max, 16 logical cores and 128 GiB RAM, running macOS 26.2 arm64.
Each invocation used a fresh Python 3.12.13 process with pysam 0.23.3,
blake3 1.0.8 and zlib 1.2.12. The capture process has no subprocesses.
Other machine activity was uncontrolled.

| Retention | Schedule | Wall seconds, median [range] | Seal and verify, median s | Highest RSS, MiB | Indexed fetches | BAM record visits | Peak cells |
|---|---|---:|---:|---:|---:|---:|---:|
| All loci | Replay | 5.587 [5.583–5.765] | 0.088 | 35.33 | 10,000 | 394,586 | 6 |
| All loci | Tile | 0.566 [0.559–0.575] | 0.088 | 35.73 | 40 | 4,175 | 879 |
| All loci | Auto | 0.567 [0.564–0.576] | 0.088 | 35.88 | 40 | 4,175 | 879 |
| K = 1 | Replay | 0.337 [0.337–0.345] | 0.052 | 35.36 | 82 | 3,298 | 6 |
| K = 1 | Tile | 0.352 [0.351–0.361] | 0.053 | 35.23 | 82 | 3,298 | 6 |
| K = 1 | Auto | 0.341 [0.338–0.344] | 0.052 | 35.41 | 82 | 3,298 | 6 |

All 18 requested captures completed within the limit. No retries. The
compressed payload in each case matched the corresponding archived
[direct CIGAR validation](hg002-results.json). Within each retention
choice every scheduled manifest matched byte for byte as well. The existing
`review.py pack` path still uses per-locus capture. Its producer fingerprint
differs because the scheduling driver adds its own source hash. Joint detail
was present at all 10,000 loci or at 82 loci, respectively. With
`--max-cells 1`, replay, tile and auto each refused dense capture with exit
2 without publishing anything, in 0.059, 0.060 and 0.062 seconds.

Each successful run consumed 28,608,701 logical input bytes from full passes
over the evidence TSV and receipt plus both BAM and index hashes twice.
Additional indexed BAM and BAI traffic was **not** traced at the compressed
byte level. OS disk-read charges were 0 to 4,096 bytes for the process,
including startup, consistent with warm caching. Read visits count every
alignment delivered by the fetch iterator before filtering. A spanning read
may be visited many times. The staged files occupied 116,358 logical bytes
for dense and 74,042 for sparse, then became the final archive by rename.
No additional spill files were created. Filesystem allocation was not measured.

Wall time includes Python startup, input checks, scheduling, capture, compression,
archive validation and publication. Seal time is a subset, covering metadata
construction and archive verification after compression. The driver checks output
hashes again outside the interval. RSS is the capture process high-water mark
through final telemetry, excluding the test driver. Neither RSS differences nor
physical I/O savings are established here. This check excludes initial native
TSV generation, downstream review and recovery from interruptions. Recheck on
unseen panels, high depth, smaller budgets and cold storage before considering
any default change.

### Reproduce

With [the normal capture dependencies](README.md) and the matching local cache,
run these checks from the repository root. The driver refuses a payload that
differs from the pinned compressed bytes, even if a new zlib version alone
changed the encoding.

```sh
python3.12 -B -m unittest discover -s research/second-look -p test_schedules.py
python3.12 -B research/second-look/validate_schedules.py \
  "$HOME/.cache/rosalind-validation/2026-09-18" --out my-schedule-results.json
```

The small tests compare published archives and offline review decisions under
different reservations, tile cuts and a tight fetch limit. They cover a
reverse read crossing a tile boundary, unmeasured gaps, reference equality,
insertions, soft clips, deletions, reference skips, zero depth, bad input and
late exhaustion. They do not prove behavior for every valid BAM.
