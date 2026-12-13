# Which candidates need another look at the reads?

A reviewer asks you to repeat an SNV screen with stricter base quality (BQ) and
mapping quality (MAPQ). Feed the original Rosalind TSV and receipt to this
research command. It reports which decisions follow from the saved data and
returns a BED of just the positions where the answer could go either way.

**What changed in the HG002 example?** Counts alone left 15 positions in doubt.
The saved histograms settled 14. A recount at the last position agreed with
the full scan. No screening decisions changed on this panel. See the
[scientific audit, results and next study](AUDIT.md).

## Try the four-position example

From the repository root, use Python 3.11 or 3.12 with pip. The example uses a
[committed TSV](../../docs/findings/evidence-engine-2026-09-05/curve/rosalind-96-1.tsv)
and [its receipt](../../docs/findings/evidence-engine-2026-09-05/curve/rosalind-96-1.manifest.json)
from the NA18507 tutorial. The only offline dependency is a prebuilt BLAKE3
wheel. The command runs independently of the Rust build and published package.

```sh
work=$(mktemp -d)
python3.12 -m pip install --only-binary=:all: --target "$work/deps" blake3==1.0.8
example=docs/findings/evidence-engine-2026-09-05/curve/rosalind-96-1
PYTHONPATH="$work/deps" python3.12 research/filter-sensitivity/sensitivity.py \
  "$example.tsv" --receipt "$example.manifest.json" \
  --bq 26 --mapq 60 --out "$work/review"
cat "$work/review/remeasure.bed"
```

The default screen requires at least ten callable reads, three ALT observations
and one ALT on each strand. These are illustrative research thresholds.
All four candidates passed at 20/20. Three still have to pass. The fourth,
`seq2:505 A>G`, has 22 ALT observations including eight forward. At most eight
observations can be lost. Those could include every forward ALT. Enough ALT
observations will survive, but support on both strands is uncertain. The BED
contains exactly `seq2  504  505` with tabs.

## Scan a region or revisit a supplied list

Start from a completed, trusted `analyze evidence` TSV with the default fields.
If creating the evidence, use [the source CLI](../../docs/researcher-quickstart.md).
Select a BED to keep all measured positions, including sites that failed an
earlier candidate screen. Preserve the original region list and receipt.

```sh
rosalind analyze evidence --alignments sample.bam --sample SAMPLE \
  --reference genome.fa --regions targets.bed --memory-budget-mb 256 \
  --format tsv --output panel.tsv
rosalind verify --manifest panel.tsv.manifest.json
```

For the previous candidate-generation rule, require at least two ALT reads
and a fraction of 1/50 among all callable observations. The fraction is
inclusive and evaluated with integer arithmetic. With the dependencies on
your Python path, run the following from the checkout.

```sh
python3.12 research/filter-sensitivity/sensitivity.py panel.tsv \
  --all-alts --bq 30 --mapq 40 --min-depth 1 --min-alt 2 \
  --min-strand 0 --min-fraction 1/50 --out panel-review
```

* With `--all-alts`, the report includes every non-reference A/C/G/T substitution
  at each supplied position, even if the ALT was never observed. This can find
  newly passing candidates when low-quality non-ALT reads leave the denominator.
* Omit `--all-alts` for a sites TSV to evaluate only its requested ALTs.
  For a different list, first use Rosalind's verified `dataset extract --sites`
  with the new VCF. Refuse missing positions or extract them from source.
* For a saved dataset, export a TSV using `rosalind dataset extract --dataset
  PATH/evidence-dataset.manifest.json --format tsv --output panel.tsv`.
  Supply `--descriptor PATH/dataset.descriptor.json` to the sensitivity
  command. The original numeric floors live in that bound descriptor.
* Both routes need `depths,alleles,strands,quality-histograms`. A name like
  `shortread-dna-readcount-v1` alone does not specify the original thresholds.
  Use the exact receipt, normally `EVIDENCE.manifest.json`.

## Read and resolve the report

| File | Meaning |
|---|---|
| `decisions.tsv` | One row per tested ALT. `baseline` applies the chosen screen at the original floors. `decision` is forced pass, forced fail or unresolved at the new floors. `final` includes any requested recount. |
| `remeasure.bed` | Zero-based half-open intervals, once per unresolved locus even with multiple ALTs. Preserved after recount as an audit trail. |
| `summary.json` | Completion record with input and code identities, screen, denominators, transitions and BLAKE3 hashes of both tables. Require this file before consuming the report. |

Depth and ALT minima and maxima describe possible counts across assignments.
They are **not confidence intervals**. Separate extrema need not occur together.
The decision accounts for that dependence. Columns beginning with `original_`
show the old observations, `bq_pass` and `mapq_pass` are separate totals, and
`recount_*` is `.` when no actual readback occurred. Zero callable depth is a
measured failure of this screen. An absent locus has no row. The input receipt
binds the measured selection, not a different BED or a whole genome.

To settle remaining cases, repeat the same command with a fresh output directory
and `--resolve-bam sample.bam`. Add the prebuilt `pysam==0.23.3` wheel to the
same Python environment. The resolver requires a recorded named sample and the
original local BAM and adjacent `.bam.bai`. It checks the read groups and
recomputes the original strand counts and quality histograms before accepting
the tightened counts. With no unresolved positions it leaves the BAM closed.
Otherwise **the resolver hashes the entire BAM and index before and after use**
and decodes reads at unresolved positions. This can dominate total cost.
Alternatively, use the BED for fresh native extraction under the same sample,
reference and flag policy. Keep unresolved rows explicit if reads are unavailable.

## Limits and recovery

* This is a source-only Python tool. The Rust CLI, wheel API and evidence format
  are unchanged. Outputs are research reports, separate from native receipts.
  It checks schema-5 claim and measurement digests, TSV identity, expected row
  count and relevant semantics. It assumes a trusted producer and immutable
  files. Unsigned hashes cannot authenticate who made the data. Run native
  verification at extraction and retain the verified artifacts.
* Only raise or retain BQ and MAPQ. Changing sample, reference, flag exclusions,
  mate treatment or lowering a quality threshold requires new evidence. Missing
  qualities never pass. Noncanonical REF, malformed rows, repeated loci and
  repeated contig blocks fail the run. Project onto canonical reference loci
  with the original dataset reader when necessary. BAM resolution excludes
  padded CIGAR at a requested position. For other formats or unsupported
  profiles, use native re-extraction.
* A failed check leaves no completed report. Fix the reported input and rerun
  into a new directory. Keep reports local under the same access controls as
  their source, including the BED. The Python process has no hard memory cap.
* The [decision argument](AUDIT.md#why-the-decision-is-sound) covers the
  retained margins only. The command makes no genotype, pathogenicity, risk
  or clinical recommendation.

## Recheck

With the two pinned dependencies available, run the following tests.

```sh
python3.12 -m unittest discover -s research/filter-sensitivity -p 'test_*.py' -v
```

The native-producer integration case runs in the Python CI job with
`ROSALIND_SENSITIVITY_BINARY` set to the built CLI. The other tests run without
that binary. The separate [HG002 driver](validate_hg002.py) checks the original
local validation cache and verifies its input hashes. See the [protocol](PROTOCOL.md)
and [historical result with its source hashes](hg002-results.json). The four-position example needs none
of that cache.

The offline command consists of [the entry point](sensitivity.py),
[receipt checks](provenance.py), [row validation](observations.py),
[decision logic](bounds.py) and [optional readback](remeasure.py).
