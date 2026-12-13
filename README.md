# Rosalind

**Revisit a sequencing result when the question changes.**

A colleague sends a revised list of single-base candidates or wants stricter
quality filters. Which candidates still pass? Where do you need to reopen the
reads? Rosalind saves the measurements behind a screen, checks what they can
still answer and marks what remains unknown.

[Start here](docs/start-here.md) · [Read the notebook](examples/second-look.ipynb) · [Build an analyzer](examples/second-look-builder/README.md) · [Scientific evidence](docs/scientific-strategy.md)

## Try Second Look offline

[Download this preview as a ZIP](https://github.com/logannye/rosalind/archive/refs/heads/codex/scientist-preview.zip)
and unzip it. From the folder containing this README, use Python 3.11 or
newer. The synthetic example uses only the standard library.

<!-- smoke:second-look -->
```sh
python3 scripts/second_look.py demo --out my-review
python3 scripts/second_look.py check my-review
```

Open **`my-review/panel/report.html`**. Both screens pass one candidate.
The passing candidate changes.

| Synthetic candidate | Original support | Higher quality | What changed |
|---|---:|---:|---|
| Position 1, A → C | 2 of 5 | 2 of 2 | Now passes. Three other observations were removed. |
| Position 2, A → C | 2 of 4 | 0 of 2 | Now fails. Both supporting observations were removed. |

The example also shows how a measured zero differs from a missing position.
Look in `my-review/revisit/gaps.bed` for the two positions needing more evidence.
[Change a rule](docs/start-here.md#change-one-rule), [try your own panel](research/second-look/README.md#work-from-your-own-evidence)
or [compare repeat requests at your site](research/second-look/FIELD_TRIAL.md).

**Research preview.** Second Look runs from this branch. The **0.5.0 source preview**
includes the native engine for extracting read evidence and the Python and Rust
interfaces. Published stable **v0.1.0** predates these features. See
[installation](docs/installation.md) and [implementation status](docs/implementation-status.md).
Screen decisions are research observations. They do not establish a genotype or diagnosis.

## Why save sequencing evidence?

A researcher may revisit the same sample to inspect a revised candidate list,
check whether an alternate base appears on both read strands, or calculate how
much of a target region reaches a chosen coverage threshold. These questions
depend on many of the same underlying read measurements.

Rosalind separates **measuring the reads** from **analyzing the measurements**.
You choose the positions, fields, sample, and read filters during extraction.
The saved dataset can then support new questions within those boundaries, with
a record of the evidence and settings each analysis used.

For example, save evidence across every position in a target BED, then review a
second candidate list and calculate a coverage report from that dataset. Saving
only the first candidate list would leave other target positions unmeasured.
Saved aggregates also cannot recover reads excluded by the original filters.

## What goes in and what comes out?

Inputs are indexed, coordinate-sorted **BAM or CRAM alignments**, a matching reference genome,
and either supplied single-nucleotide variants (**VCF/BCF**) or target intervals
(**BED**).

```text
Aligned reads + reference + selected positions
                     |
          Measure under explicit filters
                     |
            +--------+---------+
            |                  |
     Tables and receipts   Portable evidence dataset
                               |
                    Further compatible analyses
                    through CLI, Python, or Rust
```

| Output | Purpose |
|---|---|
| Evidence tables in TSV or Arrow IPC | Inspect depth, A/C/G/T counts, strand support, quality summaries, and filtering outcomes |
| Panel coverage reports | Summarize target regions while keeping uncovered positions in the denominator |
| Annotated VCF/BCF | Add read evidence while preserving supplied records, genotypes, and allele order |
| Portable evidence datasets | Query stored positions and fields without the original alignments or reference; export Parquet for other tools |
| JSON receipts (`.manifest.json`) | Record input identities, settings, producer identity, outputs, and the recipe for verification and replay |

Here, **exact** means counting eligible aligned read observations under a declared
scientific profile without silently downsampling. It does not mean a measured
allele is biologically real or that a count is a validated genotype call.

## Extract evidence from aligned reads

| Your goal | Start here |
|---|---|
| Try the workflow without preparing your own data | [Small public-data tutorial](examples/research-filter/README.md): four supplied candidate SNVs and approximately 118 KB of pinned inputs |
| Examine your own candidates or target regions | [Researcher quickstart](docs/researcher-quickstart.md) |
| Reuse and relocate saved measurements | [Saved-evidence quickstart](docs/reuse-quickstart.md) |
| Check which SNV screens survive stricter quality filters | [Source-only sensitivity tool](research/filter-sensitivity/README.md) · [HG002 results and scientific audit](research/filter-sensitivity/AUDIT.md) |
| Write a custom analysis | [Builder quickstart](docs/builder-quickstart.md) or [Python interface](python/README.md) |

For the source CLI, install Rust **1.83+** and the
[native build prerequisites](docs/analyzer-sdk.md#build-prerequisites), including
a C/C++ toolchain, CMake, pkg-config, and compression headers. If you already
have this preview, start at the build command in its root directory.

```sh
git clone --branch codex/scientist-preview --single-branch https://github.com/logannye/rosalind.git
cd rosalind
cargo build --locked --bin rosalind --target-dir target
export PATH="$PWD/target/debug:$PATH"
rosalind --version
rosalind analyze evidence --help
```

The [installation guide](docs/installation.md) covers platforms and version
selection. The Python distribution is `rosalind-bio`, imported as `rosalind`;
follow its [source installation guide](python/README.md) to obtain the matching
package and native executable. Record the source commit when sharing results
from a preview build.

## A simple workflow

### 1. Inspect evidence for supplied candidates

With an indexed reference, indexed alignments, and a supplied SNV VCF:

<!-- smoke:readme-candidates -->
```sh
rosalind analyze evidence \
  --reference genome.fa --alignments sample.bam --sites candidates.vcf \
  --memory-budget-mb 256 --output candidate-evidence.tsv

rosalind verify --manifest candidate-evidence.tsv.manifest.json
```

The TSV contains read measurements for your selected loci. Its receipt records
the inputs and settings. Verification checks the recorded content; it does not
decide whether a candidate is a true variant. The
[public-data tutorial](examples/research-filter/README.md) shows how to join
these measurements to a candidate list and interpret the columns.

### 2. Save evidence for later questions

To support later questions across a panel, measure all positions in its target
BED and request a saved dataset:

<!-- smoke:readme-save -->
```sh
rosalind analyze evidence \
  --reference genome.fa --alignments sample.bam --regions targets.bed \
  --cache-dir evidence-cache --memory-budget-mb 256 \
  --format arrow-ipc --output panel-evidence.arrow
```

The receipt identifies the portable dataset manifest. Keep the complete dataset
directory, including its partitions and metadata, when copying or sharing it.

### 3. Query the saved measurements

With the matching Python package installed, query a second candidate list and
summarize target coverage:

<!-- smoke:readme-reuse -->
```python
import json
from pathlib import Path
from rosalind import open_dataset

receipt = json.loads(Path("panel-evidence.arrow.manifest.json").read_text())
dataset = open_dataset(receipt["measurements"]["execution.evidence_dataset_manifest"])
dataset.verify()
dataset.materialize("second-candidates.tsv", format="tsv",
                    sites="second-candidates.vcf", fields=["depths", "alleles"],
                    memory_budget_mb=256)
dataset.panel_qc("targets.bed", "panel-qc.tsv", min_callable_depth=10,
                 memory_budget_mb=256)
```

These queries use the stored evidence without opening the original alignments
or reference. The second candidate list must stay within the stored positions
and supported fields. A stored position with zero qualifying observations remains
zero; an unmeasured position is unavailable and the query refuses. Use fresh
output names for each run. The depth-10 threshold is an adjustable technical
screen, not a measure of biological confidence.

## Build your own analysis

Use Python to consume bounded Arrow batches or incorporate saved evidence into
an existing analysis. The [Python, R, and SQL examples](examples/persisted-evidence/README.md)
show additional consumers and Parquet export.

For custom Rust analyzers, the SDK provides a shared interface over freshly
extracted and saved evidence. You define the statistic, required fields,
scientific parameters, and retained-memory needs. Rosalind handles input
validation, resource planning, cancellation, output publication, and receipts.
Your tests establish whether the statistic answers its intended scientific
question. The [builder quickstart](docs/builder-quickstart.md) starts with a
working candidate-summary analyzer; the [SDK reference](docs/analyzer-sdk.md)
includes the source dependency setup required for the unpublished preview.

## Validation and research results

In a [three-request comparison](research/second-look/REPEAT_CHECK.md)
on one public HG002 window, all five approaches agreed with direct reads
across 15,600 decisions. Checked Parquet finished fastest. The selective
archive used the least space among the saved alternatives. The
[field protocol](research/second-look/FIELD_TRIAL.md) lets sequencing cores
compare their usual workflow in private. Independent trials remain open.

Native validation includes independent observation checks, native/saved output
comparisons, corruption and missing-data controls, and installed-package tests.
The [small reproducibility demonstration](docs/evidence-reuse-demo.md) saves
3,159 positions, relocates the dataset, and checks candidate and coverage results
without its generated raw inputs.

A [public HG002 case study](https://github.com/logannye/rosalind/blob/2cb845e4f244f5651ed5859030a4894c207ec661/docs/findings/reproducibility-case-study-2026-10-24/README.md)
matched all 34 legacy columns at 1,000 selected positions against an
independent pysam implementation. All 27 timed query answers matched expectations,
and a separate clean hosted job reproduced saved results without the original
alignments. Its [commands and replay instructions](https://github.com/logannye/rosalind/blob/2cb845e4f244f5651ed5859030a4894c207ec661/research/reproducibility-case-study/README.md)
identify the exact tested source and artifacts. The report also compares costs
with checked Parquet; those findings apply to that fixed workload.

The research record preserves unsuccessful directions, including
[a cohort analyzer that was slower than simpler saved queries](https://github.com/logannye/rosalind/blob/70af512ecb803baa61b79abcf68ccb6d42cb990f/docs/findings/bounded-cohort-reanalysis-2026-10-22/README.md)
and [an HG001 filtering policy that removed two true candidates and failed its practical-benefit gates](https://github.com/logannye/rosalind/blob/70af512ecb803baa61b79abcf68ccb6d42cb990f/research/threshold-transfer/CONTINUATION_RESULTS.md).
Research results and green CI do not establish clinical performance or independent
adoption.

## Scope and important distinctions

- **The counting unit is a read observation.** Overlapping mates count separately.
  The default profile uses MAPQ 20 and base quality 20, with explicit read-flag
  filters. Select `--sample NAME` for multi-sample alignments or explicitly use
  `--pool-samples`. See the full [counting rules](docs/SEMANTICS.md).
- **Reuse is limited by what was measured.** Queries can select stored loci,
  change the supplied SNV ALT using stored A/C/G/T counts, or apply a downstream
  coverage threshold. They cannot undo the extraction's read-quality filters or
  reconstruct unstored fields.
- **Memory admission is cooperative.** The budget controls native resource
  planning; it is not an operating-system-enforced cap. Python and other consumers
  are responsible for memory they retain.
- **Receipts support integrity and replay.** They do not authenticate authorship
  or establish biological validity. Arrow/TSV support native byte replay with a
  matching producer; Parquet supports downstream analysis and integrity checks.
- **The current focus is short-read DNA evidence for SNVs and coverage.** CRAM has
  a [specific decoder profile](docs/SEMANTICS.md#cram-decoder-admission) and requires
  a local reference plus a complete validation pass per native run. UMI consensus,
  haplotype inference, and production/clinical variant calling are outside this
  evidence workflow.

See [core concepts](docs/concepts.md),
[benchmarks and limitations](docs/benchmarks-and-limitations.md), and
[receipts and trust](docs/receipts-and-trust.md) for further explanation.

## Documentation and contributing

| Need | Guide |
|---|---|
| Install or troubleshoot | [Installation](docs/installation.md) · [Troubleshooting](docs/troubleshooting.md) |
| Integrate into a workflow | [Nextflow and Snakemake](docs/workflow-integration.md) · [VCF/BCF annotation](docs/variant-annotation.md) |
| Understand the implementation or contribute | [Architecture](ARCHITECTURE.md) · [Contributor guide](CONTRIBUTING.md) · [Roadmap](docs/ROADMAP.md) |
| Try a task and report results | [Researcher and builder validation kit](docs/adoption-validation.md) |
| Find further documentation | [Documentation index](docs/index.md) · [Security](SECURITY.md) · [Citation](CITATION.cff) |

## License

Dual-licensed under Apache-2.0 and MIT.
