# What can a saved pileup prove after the analysis changes?

**Engineering and scientific audit • 12 December 2026**

Build Rosalind around the question a sequencing core gets after a study has
finished. *If we change the read filters, which results still stand, which
change, and exactly what do we need to remeasure?* Start with technical SNV
screens. Keep a record of every measured position so a later analyst can
also look for candidates that were originally screened out.

The [working command](README.md) implements one part of this proposal. Its
most useful result is a small, explicit list of uncertainties. A lab can give
a collaborator a reproducible answer for the rest, have the data custodian
recount the exceptions, and preserve the distinction between the two.
Genomic summaries and exception lists can themselves be sensitive.
This workflow confers no permission to distribute them.

## The audit that motivated the change

I traced the current short-read workflow on `2cb845e4f244f5651ed5859030a4894c207ec661`,
the local research branch. The [original memory idea](../../docs/history.md)
is to trade recomputation for retained state. The [engine](../../src/evidence/engine.rs)
implements that trade through budget-dependent windows, indexed reads and
deterministic aggregation. The budget remains cooperative. A general
square-root-space result would not identify which measurements a future
analysis needs.

The practical extension is to spend recomputation **where lost information can
change a decision**. Exact recovery of all filtered counts can be impossible
even when the requested yes/no screen is already settled.

| Finding | What to do with it |
|---|---|
| The [HG002 replay](https://github.com/logannye/rosalind/blob/2cb845e4f244f5651ed5859030a4894c207ec661/docs/findings/reproducibility-case-study-2026-10-24/README.md) matched 34 fields at 1,000 reference probes. Those queries kept the extraction filters fixed. | Preserve the observation contract. Test changed filters against the raw alignment separately. |
| The [saved reader](../../src/dataset/persisted.rs) correctly refuses a different profile. [TSV encoding](../../src/evidence/encoding.rs) stores callable allele and strand counts, plus separate BQ and MAPQ histograms. | Keep the refusal for new exact counts. Add a separate decision operation with explicit uncertainty. |
| The [candidate generator](https://github.com/logannye/rosalind/blob/2cb845e4f244f5651ed5859030a4894c207ec661/research/evidence-sufficiency/run_pilot.py) and [transfer pipeline](https://github.com/logannye/rosalind/blob/2cb845e4f244f5651ed5859030a4894c207ec661/research/threshold-transfer/prepare_fresh.py) scan regions and retain candidate evidence after a cutoff. In [HG001](https://github.com/logannye/rosalind/blob/70af512ecb803baa61b79abcf68ccb6d42cb990f/research/threshold-transfer/CONTINUATION_RESULTS.md) at 10/300 template retention, 336 of 5,319 assessed true SNVs were missed upstream. Subsequent filtering removed two more true candidates and just 25 of 5,697 candidates overall. | Preserve a regional denominator before selection. Measure losses at each step. This tool cannot restore an unmeasured position, a read already excluded at extraction, or support absent from the specimen. |
| In the [pilot](https://github.com/logannye/rosalind/blob/2cb845e4f244f5651ed5859030a4894c207ec661/research/evidence-sufficiency/RESULTS.md) baseline precision left too little room to reach the required improvement in average precision. In [depth calibration](https://github.com/logannye/rosalind/blob/2cb845e4f244f5651ed5859030a4894c207ec661/research/depth-calibration/RESULTS.md), matching recall after seeing the labels gave a promising ranking result, but frozen thresholds lost 20 more true positives than counts at reduced depth. | Retain the simple incumbent. The new guarantee is about a declared computation. Improving biological sensitivity requires a new study. |
| The [cohort pilot](https://github.com/logannye/rosalind/blob/70af512ecb803baa61b79abcf68ccb6d42cb990f/docs/findings/bounded-cohort-reanalysis-2026-10-22/README.md) stopped performance expansion after comparison with simpler saved queries and checked Parquet. | A new store alone has a weak case. Keep the method independent of physical storage. |

### What is distinctive

[qpileup's HDF5 strand summaries](https://adamajava.readthedocs.io/en/latest/qpileup/hdf/)
and [bam-readcount's per-base fields](https://github.com/genome/bam-readcount)
illustrate prior art in saving counts and quality statistics. A richer alternative,
[samtools mpileup](https://www.htslib.org/doc/samtools-mpileup.html), can emit
per-observation quality and mapping information. A matched comparison would need
to align flag, quality, BAQ, overlap and depth policies. A query over equivalent
Parquet margins could implement the very same bounds.

The opportunity is the combination of a specific stored profile, a decision with
a checkable reason, and selective verification whenever that reason is insufficient.
The mathematics uses standard [Fréchet bounds for one-way margins, §3](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Fienberg/Fienberg8.pdf#page=5).
The scoped search covered precomputed pileups, per-base summaries, quality
histograms, per-read quality export and contingency-table bounds. It establishes
precedents, without establishing novelty or priority.

## Why the decision is sound

**Claim FS1.** Fix a locus, ALT and original callable population under the
[read-count profile](../../docs/SEMANTICS.md). Keep that population's allele by
strand counts and its separate quality histograms. Raise either or both quality
floors, holding all other rules fixed. For every assignment of those quality
values to observations, a reported pass remains a pass and a reported fail
remains a fail. An unresolved screen admits both outcomes under those margins.
This last statement is local to one ALT. Additional measurements, including
per-allele quality sums and linkage to other positions, may exclude an assignment.

For example, take two ALT observations on the same strand. Quality pairs
(BQ, MAPQ) of (20,20) and (40,40) yield one survivor at 30/30. The pairs
(20,40) and (40,20) yield none. The histograms, means and even per-allele
quality sums agree. A procedure that returns one exact answer to both is wrong.

Let N be the original callable depth. B and M count observations meeting the
new BQ and MAPQ cutoffs separately. F and R count forward and reverse ALT,
with A = F + R. The new depth d and ALT count a satisfy

```text
L = max(0, B + M − N)       U = min(B, M)
L ≤ d ≤ U
max(0, A + d − N) ≤ a ≤ min(A, d)
```

For any d in this interval choose any d observations as survivors. The rest
can be partitioned into B−d passing BQ alone, M−d passing MAPQ alone and
N−B−M+d passing neither. All sizes are nonnegative and sum correctly. Assign
the actual quality bins within each margin's passing and failing groups.
Choosing non-ALT first or ALT first attains the two extrema at that d.
This proves feasibility without any assumption of independent qualities.

* **All pass.** The minimum depth is L. For any subset with original size k,
  its minimum remaining count is max(0, k + L − N). Test this for A, F and R.
  For d positive, the worst fraction max(0, A + d − N) / d increases or
  stays fixed with d, so test it at L. When L is zero a positive depth rule
  already fails for one feasible assignment. Different worst cases need not
  coexist because each condition must hold for every assignment.
* **Can any pass?** Let D, K, S and p be minimum depth, minimum ALT, minimum
  ALT on each strand and minimum fraction. Start at d* = max(L,D,K,2S).
  If d* exceeds U, A is below K, or either strand is below S, no assignment
  passes. Otherwise reserve S from each strand and keep ALT first, attaining
  min(A,d*) ALT. Its fraction is the best possible because min(A,d)/d never
  increases. If even that fraction is below p the answer is fail. The
  remaining cases are unresolved.
* **Counts alone.** For a strictly raised cutoff, any subset could survive if
  quality measurements were lost. The empty subset fails. A passing subset
  exists exactly when there are enough original observations for all count
  constraints and A / max(D,A) reaches p. With unchanged cutoffs all outcomes
  are exact from counts. This is the comparator, including all obvious failures.

[The implementation](bounds.py) parses uint64 count fields, uses arbitrary
precision Python integer arithmetic and compares rational cutoffs by cross
multiplication. It never estimates a joint count by multiplying percentages.
One pass reads each histogram and emits at most three decisions per locus.
Memory includes the receipt and optional descriptor (each limited to 32 MiB of
encoded input), seen contig names and the current row. Optional resolution adds
the BAM decoder, read group table and aligned pairs for one read at a time.
Files must remain immutable. There is no end-to-end RAM or runtime guarantee.

## What happened on real observations

[Prespecified development check](PROTOCOL.md) · [results with hashes](hg002-results.json)
· [independent driver](validate_hg002.py)

The input is the existing public HG002 chromosome 20 WGS window. Its 20
disjoint 500-base targets are a BED selection, not a capture experiment.
Both native and saved TSVs came from the prior macOS arm64 producer at
`9b8e12f3b6e802d2103c5ebeb5ff89a08c8d85ce`. The new check ran locally on
macOS 26.2 arm64, Python 3.12.13, pysam 0.23.3 and blake3 1.0.8.
All targets, 10,000 positions and all three possible ALTs at each position
were included in each row below. The same observations recur across rows.

| Screen | Loci needing reads with counts | With histograms | Forced pass / fail / unresolved ALTs | Pass after recount | Changed |
|---|---:|---:|---:|---:|---:|
| Original 20/20, ≥2 ALT and ≥2% | 0 | 0 | 15 / 29,985 / 0 | 15 | 0 |
| Primary 30/40, ≥2 ALT and ≥2% | 15 | **1** | 14 / 29,985 / 1 | 15 | 0 |
| Tutorial 30/40, depth ≥10, ≥3 ALT and both strands | 14 | **0** | 14 / 29,986 / 0 | 14 | 0 |

The incremental result is **14 of the 15** primary positions that counts alone
could not settle. Counting all 29,999 definite allele decisions as incremental
wins would hide 29,985 obvious failures. The one targeted recount passed.
Both tightened screens had zero actual changes, so this sample supplies no
estimate of sensitivity to genuine policy reversals. The two deliberately
constructed BAM cases change in opposite directions, including a fraction that
crosses the threshold when only non-ALT observations disappear.

The [direct CIGAR oracle](../../benchmarks/evidence/pysam_evidence.py) verified
the original 34-column rows and supplied a fresh 30/40 recount for every
position. The validation compared coordinates, alleles, old and new decisions,
bounds, BED membership, and resolved counts. Zero false definite results,
interval misses or final mismatches. The two paths share the supplied REF,
alignment and htslib lineage. This checks computation on one exposed sample.
There is no new variant truth set, clinical validation or outside adoption.

### Verification map

| Promise | Producers and observer | Evidence and open boundary |
|---|---|---|
| FS1, correct decision from margins | [Receipt checks](provenance.py) → [TSV reader](observations.py) → [bounds](bounds.py) → [command](sensitivity.py) | Both direct and saved routes exercised. [Exhaustive check](test_bounds.py) covers 18,564 multisets through six observations, 2,730 margin tuples × 72 screens. The argument above extends beyond that finite test. No machine-checked proof. |
| FS2, only unresolved loci need decoding | [BAM resolver](remeasure.py) and the CLI's single BED writer → independent full recount | One real fallback and synthetic changes verified. Matching source and BAI hashes, sample metadata and starting summaries required. No automatic CRAM or CSI resolver. |
| FS3, bad inputs cannot produce a completed report | Both input routes → TSV, BED and summary written last | [CLI tests](test_cli.py) cover corruption, duplicate rows, missing histograms, moved inputs, disagreement, zero, exact cutoffs and output reuse. No crash durability claim. |

A disposable mutation replacing L with U made the two-read collision
incorrectly pass. The exhaustive test and explicit collision test both rejected
it. The review follows these two entry routes and their named functions
manually. It does not enumerate third-party writers, other SDK analyzers or
all historical receipt dialects. A change to quality semantics, sample scope,
receipt encoding or the reducer requires rechecking the chain.

To repeat the larger check with the exact local input tree, run the following
from the repo root in an environment with the two pinned dependencies.

```sh
python3.12 research/filter-sensitivity/validate_hg002.py \
  "$HOME/.cache/rosalind-validation/2026-09-18"
```

The cache is separate from a Git checkout. The driver verifies eight pinned
inputs and never acquires data. The [prior workload description](https://github.com/logannye/rosalind/blob/2cb845e4f244f5651ed5859030a4894c207ec661/docs/findings/representative-evidence-2026-09-06/README.md)
describes the panel design. An independently rebuilt cache may have different
receipts and requires a separate validation record.

## What deserves the next investment

**First, measure what a research group actually avoids.** The new result passes
the narrow decision-count gate. It could still lose on a local machine.
The resolver hashes the whole BAM and index twice, and adjacent positions can
share compressed blocks. An analyst who already has fast access to the reads
may be better served by one full extraction. The offline-only case is especially
valuable when raw data access requires a separate custodian request.

I would use the following provisional gates before promoting this workflow.

1. **Freeze real requests before opening outcomes.** Recruit a sequencing core
   with recurring panel reviews under its own data permissions. Record changed
   thresholds and analyst tasks in advance. Use new specimens across coverage
   levels and instruments. Keep development cases, including this panel,
   outside confirmation. Use the specimen as the paired unit. Estimate how
   many independent samples are needed from a separate pilot.
2. **Compete against the strongest alternative.** Compare full native reruns,
   counts with targeted rereads, this method on both native and equivalent
   Parquet inputs, and stored joint observations. Match scientific policies,
   sample scope, verification and output. Charge each arm acquisition, initial
   extraction, storage, decoding, integrity checks, exceptions and analyst
   work. Randomize order within cache conditions. Record raw access requests,
   bytes read and time to a completed correct report, including failures.
3. **Stop on one incorrect definite result, lost request or wrong sample.**
   For adoption, require repeated use by two independent analysts and a
   meaningful improvement over the strongest equivalent alternative. My
   provisional target is a 25% reduction in median completed-review time
   with a paired 95% interval excluding no gain. Report fully offline reviews
   separately. If the effect vanishes after verification, keep this as an
   audit tool.
4. **Store extra information only for demonstrated gaps.** For recurring
   policies, record counts by allele, strand and the joint BQ/MAPQ bins
   partitioned at the declared cutoffs. Each permitted stricter query becomes
   an exact sum of cells. New cutoffs that split bins still need bounds or
   reads. Measure the cost against the complete joint observation baseline
   before changing any native format.
5. **Then address the larger biological loss.** On untouched samples, preserve
   a regional denominator, compare prespecified candidate rules and a strong
   independent caller, and account for truth missed before selection, truth
   removed later, unknown labels and total review load separately. Require a
   gain in end-to-end assessed recall at a fixed review budget. This development
   diagnostic has not demonstrated that gain.
