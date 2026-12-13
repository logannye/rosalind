# Second look · development protocol

Recorded 12 December 2026 before coding on local base 2cb845e4 plus the existing
filter-sensitivity research tree. This is a source experiment outside the 0.5
candidate. The HG002 window and its previous outcomes are known. Use no holdout
or clinical interpretation. All results are exploratory.

## Question and decision

Can a researcher answer a family of changed SNV screens with no access to
original reads at review time? Keep the named sample, reference, initial
observation rules and complete measured position set fixed. Consider all
three non-reference bases per position. Quality floors may only increase.
Retain original strand counts and quality histograms everywhere. For sites
where any single ALT meets a chosen original count K, retain joint callable
counts by base, strand, base quality and mapping quality, including the
reference. For K = 0 keep detail everywhere. A screen requiring at least K
supporting observations cannot pass elsewhere. A fraction can increase when
other reads disappear, so never prune by the original fraction or initial
pass list. For a less restrictive support requirement, use the existing
conservative bounds and explicitly report unresolved cases.

A complete answer is a set of screen decisions. Exact revised counts are a
separate claim. Keep the full measured denominator and distinguish missing
measurements from zero. Reject source conflicts, altered evidence, invalid
input and weaker quality floors. Require a new destination and completion
record. Review must run using standard Python with the original files hidden.
Keep data local. A digest detects changes relative to a trusted record and
does not establish authorship.

## Development comparison

One fixed public HG002 chromosome 20 window, 20 BED intervals, 10,000 positions
and 30,000 alleles per policy. Use the pinned inputs and hashes in
[the earlier pilot](../filter-sensitivity/hg002-results.json). Compare the
same gzip representation with all detail, K = 2 and no detail. Charge the
whole artifact including its manifest. Record query outputs separately.
Include the original 20/20 screen with minimum depth 1, ALT 2, fraction 1/50
and no strand minimum, its 30/40 version, the 30/40 depth 10, ALT 3 and one
per strand example, a stricter exclusion control and an out-of-family
one-read screen. Use direct BAM CIGAR counts as the independent reference.
Count all changed decisions by direction, wrong definitive answers, incorrect
exact counts, unresolved decisions, detailed loci and total retained bytes.
Keep the original zero-change results visible. Include synthetic reversals in
both directions and malformed input controls. A technical reversal on a stress
control is not a discovered variant.

Stop promotion for any incorrect definite answer, any supported but unresolved
decision, incorrect count, sample confusion, lost position or silent fallback.
A smaller artifact on one specimen permits further investigation only. No
speed, peak RAM, general compression, adoption or clinical claim. Compare
against simpler fixed-policy answers and other formats in the next study.

## Exploratory extension after the first plan

The summary-only projection left 58 positions unresolved across the five
policies. K = 2 projects 57, all for the one-read stress test. In addition
to the original three arms, inspect the planner's suggested K = 1 and an
explicit list of policies that directs capture only to the union of those
unresolved positions. Check the latter against the actual summary-only BED.
Compare every decision against the same fresh oracle and charge the extra
policy metadata. These two additions use exposed results. They test feasibility,
not how well an unseen policy would generalize. Keeping just the decisions
for fixed questions is a simpler alternative.

The first full report used about 9.2 MB, dwarfing the archive. A second
exploratory check projects the review table to include all policy rows
for any ALT with a pass or unresolved decision in any policy. Check every
output row and aggregate against the original table and count omitted
all-fail ALTs. This projection is an optional worklist, not a substitute
for exact measurements on omitted rows.
