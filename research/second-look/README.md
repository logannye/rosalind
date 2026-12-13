# Second Look

**Which candidates still pass after I change the rules?**

Compare several single-nucleotide screening rules on the same measured
positions. A local report shows gains, losses and questions that still need
reads. The planner tells you where extra detail would help before you open
the alignment. You can also work entirely from a previously saved table.

This is a source-only Python research tool. Run commands from the repository
root using Python 3.11 or 3.12. It is separate from the native preview and
has no hard memory guarantee. [Scientific strategy](../../docs/scientific-strategy.md)
· [HG002 comparison](RESULTS.md) · [Counting rules](../../docs/SEMANTICS.md)

## Choose the question

| You need to | Start here |
|---|---|
| First run with no installation | [Guided walkthrough](../../docs/start-here.md) |
| Build a statistic from checked decisions | [Plain Python example](../../examples/second-look-builder/README.md) |
| Decide whether to change a workflow | [Five local alternatives](REPEAT_CHECK.md) and [field study](FIELD_TRIAL.md) |
| Plan capture under limits on working cells and BAM fetches | [Schedules and measured tradeoffs](SCHEDULES.md) |
| Apply a revised list, preserve duplicates and request only missing evidence | [Six-request walkthrough](REVISIT.md) |
| Count supporting specimens while keeping absent samples visible | [Pinned cohort](REVISIT.md#keep-the-cohort-intact) |
| Compare recall at the same number of review slots | [Study protocol and synthetic adverse result](IMPACT.md) |
| Explore a different observation unit | [Synthetic survey nights](ASTRONOMY.md) |
| Check a saved result against original observations | [Experimental audit](REVISIT.md#audit-a-saved-result) |

## Try it with no packages or downloads

Use a fresh output directory. The example deliberately contains one change
in each direction, a measured zero and an unresolved question.

```sh
tool=research/second-look
work=$(mktemp -d)
python3 "$tool/review.py" demo --out "$work/example"
python3 "$tool/review.py" verify "$work/example"
python3 "$tool/review.py" compare "$work/example" \
  --policies "$tool/demo.tsv" --focus --out "$work/review"
cat "$work/review/decisions.tsv"
printf 'Open %s/review/report.html\n' "$work"
```

Open the printed file locally. Both the original and higher-quality screens
have **one pass**, but the identity changes. At position 1 two supporting
observations survive while three other reads drop out. At position 2 the two
supporting observations disappear. Position 3 was measured at zero depth.
At position 4 the separate quality histograms cannot tell which allele
survives. The one-read screen therefore remains open and the BED contains
only `toy 3 4` with tab separators.

Try copying [demo.tsv](demo.tsv), deleting its last line and comparing again
with a different destination. The remaining review is complete. This example
uses a distinct synthetic archive format and makes no claim of BAM provenance.

## Work from your own evidence

Keep inputs immutable during each command. Plan and capture use prebuilt
packages. Install in your preferred Python environment. Only joint capture
needs pysam. Offline comparison and verification use the standard library.

```sh
python3 -m pip install --only-binary=:all: blake3==1.0.8 pysam==0.23.3
```

Start with a completed, trusted Rosalind v5 named-sample evidence TSV, its
receipt and the original observation rules. If starting with aligned reads,
the [source preview](../../docs/installation.md) can create this input.

```sh
rosalind analyze evidence --sample SAMPLE --reference genome.fa \
  --alignments sample.bam --regions targets.bed --memory-budget-mb 256 \
  --format tsv --output panel.tsv
rosalind verify --manifest panel.tsv.manifest.json
```

Second Look requires a unique ID and a nonempty sample name (`SM`) on
**every** read group, even unselected groups. Native extraction alone can
accept some inputs outside this narrower scope.

Select the whole intended region. A sites-only TSV covers just the positions
it contains. Every measured position must have an A/C/G/T reference. Include
`depths,alleles,strands,quality-histograms` or use the default full fields.
For a verified `dataset extract` export, supply the associated
`--descriptor dataset.descriptor.json` to both plan and pack. Use
`--receipt PATH` for a nonstandard receipt name.

### Choose questions before choosing storage

Edit a copy of [policies.tsv](policies.tsv). The first line gives the required
tab-separated columns. The next row defines the baseline with the original
quality floors. Add 1–63 comparison rows with unique names. All minima are
inclusive. BQ and MAPQ can only increase from the original floors. Depth and
ALT minima are positive integers. The strand minimum applies to each ALT
strand separately. The fraction uses callable depth and accepts exact rational
or decimal input such as `1/50` or `0.02`. These example policies include
stress controls. They are not recommended biological thresholds.

```sh
tool=research/second-look
python3 "$tool/review.py" plan panel.tsv --policies my-rules.tsv
```

The JSON shows the number of positions needing detail, their total original
callable observations, and projected unresolved decisions by policy for each
cutoff. `recommended` is the highest tested cutoff leaving no open decisions,
including summaries alone when sufficient. It is null if no tested choice
suffices. `for_policies` counts the positions requiring detail for the supplied
questions specifically. Predictions assume successful capture and refer to
decisions, not bytes, runtime, or availability of exact revised measurements.

| Goal | Capture choice | Scope |
|---|---|---|
| Stay offline with only existing measurements | `--retain-alt none` | No BAM needed. Uncertainty is explicit. |
| Cover future screens requiring at least K reads for one ALT | `--retain-alt K --bam sample.bam` | K = 1 covers all supported positive ALT-count minima. K = 2 may leave one-read questions open. |
| Preserve exact counts even at reference-only positions | `--retain-alt 0 --bam sample.bam` | Retains joint counts at every position. |
| Save detail only when current rules need it | `--for-policies my-rules.tsv --bam sample.bam` | Covers that table. Future questions can still use saved evidence and may remain unresolved. |

For example, to preserve flexibility for future questions, use the following
capture. Record the printed archive SHA-256 in a trusted location.

```sh
python3 "$tool/review.py" pack panel.tsv --bam sample.bam \
  --retain-alt 1 --out sample.archive
python3 "$tool/review.py" verify sample.archive
```

The optional source is always explicit. It must be the original local BAM
with its adjacent `.bam.bai` and matching sample groups. Supplying a BAM
hashes the entire pair before and after use. Large files, many separate
fetches and high depth can make capture expensive. Padded CIGARs in detailed
reads are unsupported. The reader needs the original files only at capture
when joint counts are required. Plan and offline summary capture require a
trusted receipt and do not establish the original BAM's current contents.

### Compare again from another location

Move the complete archive directory and use a trusted copy of the source
tree. Supply `--expect SHA256` to verify or compare against an independently
saved archive identity. The query never searches for alignments.

```sh
python3 "$tool/review.py" compare sample.archive --policies my-rules.tsv \
  --focus --require-complete --out review-01
```

Check `summary.json` before consuming any results. The directory must be
new for every run. Its parent must exist. A partial review is a valid
description of uncertainty. By default both complete and partial reports
exit 0. With `--require-complete`, a partial report exits 3 and remains
available for follow-up. Invalid arguments or inputs exit 2. Ignore any
interrupted directory without its completion record and choose a new path.

| Artifact | How to read it |
|---|---|
| `report.html` | Open locally. Changes are relative to the first policy. A technical pass is evidence under a rule, never a genotype or clinical conclusion. |
| `decisions.tsv` | One row per measured position, non-reference allele and policy in the full view. Coordinates are one-based. Dots indicate unavailable exact counts. |
| `remeasure.bed` | Zero-based half-open intervals, one per position with an unresolved decision across any policy. Re-extract these sites under the required rules with the original sample and reference. |
| `summary.json` | Status, sample, policies, totals, count of omitted all-fail ALTs, input identity, producer hashes and SHA-256 of the three outputs. |

`--focus` keeps the entire policy history of an ALT if it passes or remains
unresolved under any policy. Remove the flag for all rows. Both views retain
the full denominator. A missing table row is never evidence of zero depth.
`review.py compare` covers the original inventory. Use [`revisit.py`](REVISIT.md)
for an additional candidate list or to extend coverage.

**How answers are established.** When all observations survive or none can
survive, the exact counts follow immediately. Otherwise, a detailed position
uses the joint base, strand, base-quality and mapping-quality counts. For a
summary-only position the [existing bounds](../filter-sensitivity/AUDIT.md)
test whether every compatible arrangement gives the same answer. A definite
decision can therefore have unknown exact counts. The stored summaries
cannot reverse original filtering or recover read linkage.

Treat archives and all derived files as sensitive. A local archive contains
`manifest.json` and a compressed stream of position rows. Its digest binds
the metadata and compressed payload. Integrity checks detect changes relative
to trusted bytes. They cannot authenticate a producer or grant permission to
distribute data. Use trusted immutable local inputs and a single writer.
There is no power-loss durability, long-term format or cross-version promise.

See the [development protocol](PROTOCOL.md), [independent driver](validate_panel.py)
and [aggregate results](hg002-results.json) for the precise scope of the check.
