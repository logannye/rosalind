# Quality sensitivity v1 • implementation and validation plan

Recorded before implementation against Rosalind 2cb845e4. This is a new development
diagnostic on existing, previously exposed benchmark materials. The historical
filtering studies are closed. There is no tuning, retraining, truth evaluation,
clinical inference or fresh generalization test.

## Promise and limits

For one immutable evidence TSV from a completed v1 direct extraction or a saved
dataset query with matching descriptor, evaluate an inclusive technical screen
on the same callable read population after raising BQ and/or MAPQ. Keep counting
mates separately. Compare all non-reference bases at each measured A/C/G/T
position in scan mode, or each requested ALT in sites mode. Report zero depth,
refuse missing fields, duplicate loci and threshold relaxation. Never infer
coverage outside the TSV. Preserve each starting decision, depth and ALT bounds,
and distinguish forced pass, forced fail and unresolved. Emit one BED row per
unresolved locus. A separate optional step can use the original indexed BAM to
settle those loci. No claim about count accuracy for an unknown joint table.

## Fixed checks

1. Show a collision. Exhaust small populations with arbitrary assignments of
   allele and strand, passing BQ and passing MAPQ. Compare the claimed extrema
   and decisions with explicit joint observations. Include equality, a fraction
   crossing, nontrivial strand constraints, zero and large integer cases.
2. Use the four historical NA18507 loci for a runnable example and a failure
   neighbor. Exercise both direct and persisted provenance, invalid threshold,
   payload changes, metadata mismatch and malformed summaries. Outputs from a
   failed run must have no completion record.
3. Compare with full independent BAM recount on the cached HG002 chr20
   window-bam-regions panel from the 2026-09-18 representative validation.
   Use all 20 targets, each 500 bases. Reconcile the original BED and all
   10,000 TSV rows and test all three non-reference alleles at each canonical
   REF, including unobserved alleles. Use no prior candidate filter. These
   probes share one specimen, reference bases and alignment. Treat all results
   as descriptive paired counts, never independent population observations.

   | BQ / MAPQ | Min depth | Min ALT | Each strand | Min ALT fraction | Purpose |
   |---|---:|---:|---:|---:|---|
   | 20 / 20 | 1 | 2 | 0 | 1/50 | Identity control |
   | 30 / 40 | 1 | 2 | 0 | 1/50 | Primary, previous generation rule |
   | 30 / 40 | 10 | 3 | 1 | 0 | Tutorial screen |

   Freeze the original 20/20 profile. For each row count all definite and
   unresolved allele decisions, loci requiring reads, old/new passing and changed
   decisions. Report the subset that could pass even with counts alone. Under
   tightening alone any subset could remain without histograms, so count-only
   can eliminate alleles with inadequate depth, ALT or either strand, or no
   way to satisfy the fraction at the smallest eligible depth. At unchanged
   filters counts alone suffice. Also compare with a full recount, which knows
   the joint assignments. Verify the resolved result against every fresh decision.
   The pilot passes correctness only with zero wrong definite decisions, zero
   interval misses, complete fallback coverage and no lost or duplicate rows.
   Any discrepancy blocks the affected claim. Preserve failed checks, repair
   software defects and repeat the same cases. Never replace a difficult case.

## Decision

A smaller unresolved set than counts alone on the primary task warrants a
separate cost study. A tie fails the incremental-value test even if most rows
are decidable. Report the effect among count-eligible loci. Fewer loci may mean
no fewer compressed blocks or less work. No elapsed time, speedup, storage,
clinical performance, deployment or adoption conclusion follows. Use existing
public research benchmark extracts locally. Keep raw and row-level outputs
local, retain only aggregate evidence and content identities. No registry,
release, new native build, upload or external evaluation is part of this check.
