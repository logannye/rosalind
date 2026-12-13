# Reopen a study without losing its denominator

[Choose a capture schedule](SCHEDULES.md) · [Study scoring](IMPACT.md) · [Cross-check a report](#audit-a-saved-result)

**Start with the changed question.** The list can include new alleles, repeated
requests and positions outside your last panel. Keep the named sample, counting
rules and reference fixed. These commands evaluate research screens on single
nucleotide substitutions. They do not establish a genotype or a diagnosis.

## Try six requests without the original reads

From the repository root use Python 3.11 or 3.12 and a new working directory.

```sh
tool=research/second-look
work=$(mktemp -d)
python3 -B "$tool/review.py" demo --out "$work/toy"
python3 -B "$tool/revisit.py" "$work/toy" \
  --candidates "$tool/requests.tsv" --policies "$tool/demo.tsv" \
  --out "$work/first"
cat "$work/first/decisions.tsv"
cat "$work/first/gaps.bed"
```

The sixth request repeats the first. Both appear in the original order.
Position 1 has reads but no support for G. Position 3 has zero callable depth.
Position 4 needs a joint count for the one-read screen. Position 5 has no
measurement. Only the last two positions appear in the BED. The synthetic
archive has no source to reopen.

| Observation | Interpretation |
|---|---|
| `measured` with ALT count 0 | The position originally had callable evidence. This ALT has no surviving observations under the displayed policy. |
| `zero_depth` | The position was measured and had no original callable reads. |
| `unmeasured` | The inventory does not contain this position. All decisions remain open. |
| `missing` | The roster declares that the entire specimen is unavailable. |
| `bounds` | Separate quality histograms suffice for some decisions. All four exact count fields are dots. |
| `unresolved` | No definitive answer. Never convert this to a failing screen. |

## Fill only requested gaps

Use the [capture guide](README.md) for the original evidence, dependencies and
policy columns. The candidate TSV has the four tab-separated columns
`contig pos ref alt`. Use a visible ASCII contig without whitespace or leading
`#`, a one-based position and distinct uppercase A/C/G/T bases. A position
cannot have two reference alleles. Each candidate gets every policy in input
order. The transition compares with the first policy. The BED collapses duplicate
gaps and sorts contig names lexically, then numeric coordinates. Intervals are
zero-based and half-open.

```sh
# Substitute the saved archive identity and local inputs.
python3 "$tool/revisit.py" sample.archive --expect "$ARCHIVE_SHA" \
  --candidates changed.tsv --policies rules.tsv --out first-pass
cat first-pass/gaps.bed

# Run only where the original files are authorized and available.
python3 "$tool/revisit.py" sample.archive --expect "$ARCHIVE_SHA" \
  --candidates changed.tsv --policies rules.tsv \
  --receipt panel.tsv.manifest.json --bam sample.bam --reference genome.fa \
  --require-complete --out completed

# Use the new printed digest to pin the extension on the next offline review.
python3 -B -E -S "$tool/revisit.py" sample.archive --expect "$ARCHIVE_SHA" \
  --candidates changed.tsv --policies rules.tsv \
  --delta completed/delta.json --delta-sha256 "$DELTA_SHA" \
  --require-complete --out reopened
cmp completed/decisions.tsv reopened/decisions.tsv
```

By default a complete review guarantees screen decisions. Add `--counts`
consistently if you need all four revised counts. This can require many more
reads. A complete review without any gaps opens no original data and produces
no new delta, even with source flags. Each new delta is cumulative for its
**one original parent archive**. When extending a previous delta, provide
the earlier `--delta` and `--delta-sha256` along with the sources. Keep older
versions intact. A missing or mismatched pin fails.

For an existing position, the original BAM and adjacent `.bam.bai` must match
the sealed receipt. For dataset extracts supply the original `--descriptor`.
Recounted base, strand and quality margins must agree with the summary.
Positions outside the inventory also need the original `--reference` and
adjacent `.fai`, both identified in the source metadata. A same-named contig
alone cannot establish the reference. Scope is always the supplied BAM.
Verify that it represents the requested territory before interpreting absence
of reads in a restricted export. A new position with an unavailable quality
array on an otherwise eligible overlapping read requires native re-extraction.
The Python reader can hide mixed missing and valid qualities in that case.
Unsupported inputs fail the whole extension.

**Selective access means selective decoding.** The full archive is verified.
The BAM and index are hashed before and after access. A supplied reference
and index are also hashed when extending. Only distinct requested gaps need
indexed BAM fetches. Avoiding most fetches can still require reading the
entire source for integrity. Do not infer a latency reduction from the gap count.

## Keep the cohort intact

Create a local tab-separated roster. Use the exact archive sample ID once.
Paths are relative to the roster file or absolute. Dots across all four
remaining fields preserve a missing specimen in the denominator. A file that
unexpectedly disappears fails verification. Repack older archives lacking a
reference digest before combining specimens.

```text
sample	archive	archive_sha256	delta	delta_sha256
S1	first.archive	<archive 1 digest>	completed/delta.json	<delta digest>
S2	second.archive	<archive 2 digest>	.	.
S3	.	.	.	.
```

Inspect the roster against the study enrollment list and preserve its SHA-256
independently, for example with `shasum -a 256 roster.tsv`. Supply that frozen
value on every use. The command checks archive identity, version, sample ID,
reference digest and original quality floors, and validates every archive and
extension in full. It cannot detect omitted participants in the original roster
or determine donor independence.

```sh
python3 -B -E -S "$tool/cohort.py" roster.tsv --expect "$ROSTER_SHA" \
  --candidates changed.tsv --policies rules.tsv --at-least 2 --out cohort-full
python3 -B -E -S "$tool/cohort.py" roster.tsv --expect "$ROSTER_SHA" \
  --candidates changed.tsv --policies rules.tsv --at-least 2 \
  --aggregate-only --out cohort-question
```

The default writes `members.tsv` in roster, request and policy order, plus
`aggregate.tsv`. If P members pass and F fail among N enrolled, the final
number of passes is between P and N−F. Every unresolved, unmeasured, missing
or skipped member can add at most one pass. A minimum K is satisfied if P ≥ K
and impossible if N−F < K. Otherwise it remains unresolved. For example, with
one pass, one failure and one absent specimen, the answer is yes for K=1,
unknown for K=2 and no for K=3.

`--aggregate-only` may skip further decisions after either threshold is
settled. It still verifies every member and counts known absence. The interval
can be wider, skipped decisions are reported separately and there is no
`members.tsv`. It cannot produce a list of passing specimens. Completeness
refers to the requested output, so a complete aggregate can coexist with
missing samples. [Tests](test_revisit.py) enumerate every three-state
assignment and binary completion through five members, and exercise original
reads, a pinned extension, missing specimens and invalid late members.

## Audit a saved result

`audit.py` is an experimental conformance check for two local producers.
It compares ordered observation identity, coverage, definitive answers and
all reported exact counts. A checked partial result remains partial. Each
`audit.json` declares the unit, permitted changes, dependencies, producer
hashes and scope of the independent calculation.

```sh
python3 "$tool/audit.py" snv sample.archive --expect "$ARCHIVE_SHA" \
  --candidates changed.tsv --policies rules.tsv --report completed \
  --evidence panel.tsv --receipt panel.tsv.manifest.json \
  --bam sample.bam --reference genome.fa --out checked

sky="$tool/sky-example"
python3 "$tool/astronomy.py" pack "$sky" --out sky.json
# Use the archive_sha256 from the trusted capture.
python3 "$tool/astronomy.py" compare sky.json --expect "$SKY_SHA" \
  --policies "$sky/policies.tsv" > sky-review.json
python3 "$tool/audit.py" sky sky.json --expect "$SKY_SHA" \
  --raw "$sky" --policies "$sky/policies.tsv" --report sky-review.json --out sky-checked
```

For a review that consumed an earlier extension, supply that input via
`--delta`. The audit reads its expected hash from the review. It checks
newly emitted extensions automatically. The genomic audit reads the entire
source TSV and directly traverses the BAM CIGAR for each measured request.
It uses the existing [oracle](../../benchmarks/evidence/pysam_evidence.py)
and its own threshold calculation. It shares the input parsers and source
authorization checks. The reference comes from the verified TSV or the
original FASTA for new positions. It checks missing entries against the
inventory without imputing genotypes. The sky audit uses raw SQL over
[the synthetic survey](ASTRONOMY.md). Both implementations are internal.

**Failure and resource limits.** Use immutable files, one writer and a new
output path. For `revisit` and `cohort` check `summary.json` last. Partial
reports exit 0 by default or 3 with `--require-complete`. Invalid inputs
exit 2. Ignore interrupted output without a completion record. Keep original
inputs and re-run to a new directory. No power-loss durability is promised.
The request limit is 8 MiB and 100,000 rows. Deltas are limited to 64 MiB
serialized. The roster limit is 1 MiB and aggregate state holds at most
500,000 request-policy pairs. Memory also scales with requested rows, joint
cells, unpacked delta and Python object overhead. The genomic audit can
repeat fetches for multiple ALTs. No RAM ceiling or stable plugin API is
provided. Unrecognized versions fail. Keep the matching reader or regenerate
from original sources. Never edit version tags to force compatibility.

## What the development check establishes

On the exposed HG002 chromosome 20 window, starting with summaries alone,
we requested every ALT in reverse position and base order. The five rules
produced 150,000 decisions. Of the 58 initially open, 19 passed after
readback and 39 failed. All 149,942 prior definite answers were unchanged.
The new 8,449-byte delta contained exactly 58 positions. Reopening the
archive and delta without source access reproduced the full completed table
and empty BED byte for byte. A separate traversal agreed with all 150,000
decisions and all 82,266 reported exact counts. The other 67,734 rows
deliberately omit counts. These 87 passing policy rows can include repeated
alleles and are not a truth set.

[Aggregate evidence](hg002-revisit.json) · [Validation driver](validate_revisit.py)
· [Capture comparison](SCHEDULES.md). Reproduce with the original local cache.

```sh
python3.12 -B "$tool/validate_revisit.py" \
  "$HOME/.cache/rosalind-validation/2026-09-18" --out my-revisit.json
```

This is a technical check of one known panel. New territory was tested with
synthetic indexed sources. Cohort examples are synthetic. No independent lab
reuse, clinical validation, general performance improvement or scientific
discovery follows from these checks.
