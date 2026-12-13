# Does a second look put more true SNVs in the review queue?

**Research protocol and synthetic controls only. The independent S08 study remains open.**
The unit of work is one specimen, position and alternate allele reaching the top
of a ranked list. Holding the number of slots constant controls queue length.
Time spent on difficult reviews, human accuracy, biological validation and
clinical utility are separate questions.

## Reproduce a loss and a tie

Run from the repository root with Python 3.12. No dependency install or reads
from an alignment file are needed. Use a fresh output directory.

```sh
set -eu
tool=research/second-look/impact.py
study=research/second-look/impact-example
work=$(mktemp -d)
lock=$(python3.12 -B -S "$tool" freeze "$study" --out "$work/lock.json")
seal=$(python3.12 -B -S "$tool" seal "$study" --lock "$work/lock.json" \
    --expect "$lock" --out "$work/seal.json")
python3.12 -B -S "$tool" score "$study" --lock "$work/lock.json" \
    --expect "$lock" --sealed "$seal" --out "$work/report.json"
cat "$work/report.json"
```

Each successful command prints the SHA-256 of the new output on its last line.
An input error exits with status 2. Keep the original files and failed attempt
record. Correct input errors before unblinding. Never silently drop an arm or specimen.

The [fixture](impact-example/) has two invented specimens, four positions each,
24 possible SNVs, eight positives, two unknowns and two review slots per specimen.
It uses handwritten arm tables and illustrative method and specimen identifiers.

| Arm | True SNVs reviewed | Missed at generation | Filtered | Below cutoff | Negative reviews | Unknown reviews |
|---|---:|---:|---:|---:|---:|---:|
| Second Look | 2/8 | 2 | 2 | 2 | 1 | 1 |
| Caller | 4/8 | 0 | 2 | 2 | 0 | 0 |
| Count screen | 2/8 | 2 | 2 | 2 | 2 | 0 |

All three arms receive four slots. Second Look loses 25 percentage points
against the caller and ties the count screen on assessed recall. Even perfect
reconstruction of a screen cannot recover candidates never generated.
These numbers test the accounting. No real caller was run.

## Freeze before selection

Use v1 for small, fully enumerated SNV panels with one independent specimen per
donor. It loads all rows into memory. Keep inputs, specimen-level output, lock
files and hashes inside authorized local research storage. Use pseudonymous IDs.
Hashes can link records and do not anonymize them.

1. Obtain study oversight and data permissions. Reserve consecutive eligible
   new donors, with all related specimens and requests excluded from development.
   Exclude development cohorts, HG002, reused families and technical replicates.
   Record access and relatedness checks. Use a separate pilot to justify the
   budget K and size for the proposed one percentage point margin and paired
   intervals below. Freeze enrollment size, sampling frame, exclusions, stopping
   rules and missingness plan. No interim tuning, replacement or optional stopping.
2. An independent custodian freezes the reference version, targets and complete
   truth inventory before any candidate selection. Use an independent validated
   truth source and assessment mask. Normalize alleles on the same reference.
   Mark ambiguous overlaps, unsupported complex alleles and positions outside
   confident assessment unknown. Absence from a call set alone cannot establish
   a negative. Do not choose targets using observed positives. Label every ALT,
   even when every method will miss it. Retain independent source hashes,
   adjudication rules and the reference-derived label-free allele list.
3. On disjoint pilot data choose the strongest relevant supported caller and
   simple count screen under the same information and slot constraints. Include
   the current workflow in that search. Record contenders, versions, validation,
   resources, tuning budgets and rationale. Specify each arm's generator, raw
   candidate boundary, filter, rank score and deterministic tie break. Match
   samples, reads, regions and reference. Do not restrict one arm to another's
   candidates or fill short queues after seeing labels. For a mechanism check,
   also record whether the count comparator uses identical generation and rank.
   A comparison of different generators measures the combined workflow.
4. Pin these choices in externally archived method recipes and study plan.
   Use [protocol.json](impact-example/protocol.json) as an exact schema. Set
   `cohort` to `prospective`, freeze `review_budget` as positive K, map unique
   specimen IDs to their S06 archive hashes, and pin one selected policy name
   and its policy file digest. Each of the three named methods must have a
   distinct SHA-256 of its complete recipe including the plan digest and
   executable identities. Verify these externally. Use 64 lowercase hex digits.
   Supply safe ASCII identifiers with letters, digits, dots, underscores or
   hyphens, starting with a letter or digit, maximum 128 characters.
5. Run `freeze` as custodian, preserving the lock and its digest in an independent
   dated record. Provide only the lock, label-free plan and allowed inputs to
   the prediction team. Keep truth inaccessible. Produce all three arms,
   then run `seal` before release of labels. Independently record the seal hash
   and the frozen source artifacts. The custodian runs `score` once with those
   prior digests. Prospective scoring requires the seal and rechecks S06
   adaptation. The synthetic fixture permits external arms and optional seal.

These checks detect changed bytes relative to trusted digests. A local program
cannot establish the chronology, independence, identity of donors, source
completeness, fairness of comparators or validity of the truth assessment.
The custodian must verify these before interpreting results.

## Input contract and S06 connection

Use UTF-8 TSV with the indicated header names in order. Use plain nonnegative
decimal integers without padding. See the [example tables](impact-example/).

| Study file | Tab-separated columns |
|---|---|
| `regions.tsv` | `specimen contig start end` |
| `truth.tsv` | `specimen contig pos ref alt label` |
| `priority.tsv` | `specimen contig pos ref alt generated priority` |
| `second_look.tsv`, `caller.tsv`, `counts.tsv` | `specimen contig pos ref alt generated passed rank` |

Regions are disjoint zero-based half-open intervals. Every other table must
cover every regional position with one-based `pos`, a single uppercase A/C/G/T
REF and each of its three different ALTs exactly once. Labels are `positive`,
`negative` or `unknown`. Use 0/1 flags. A passing candidate must be generated.
Rank passing rows 1 through N per specimen and method, with dot for all others.
Only ranks 1 through K reach review. Missing alleles, duplicate ranks, competing
REFs, non-nested flags and fewer than K passing rows invalidate the comparison.
Report such failures against the full enrollment denominator.

For prospective Second Look, produce `priority.tsv` externally before screening.
Assign each generated allele a unique priority from 1 through M per specimen,
with dot for nongenerated alleles. Use only blinded information. Run
[revisit.py](revisit.py) per specimen with exactly those generated candidates
and the frozen `STUDY/policies.tsv`. Use canonical candidate TSV columns
`contig pos ref alt` with LF including the final newline. Save each review in
`STUDY/revisits/SPECIMEN/`. Then, in the blinded study directory, before sealing,
run the following with the previously pinned lock and digest.

```sh
python3.12 -B -S "$tool" adapt "$study" --lock "$work/lock.json" \
    --expect "$lock" --out "$study/second_look.tsv"
```

The adapter checks sample, archive and policy identity, candidate hash,
ordered requests, output hashes, totals and measurement coverage. Duplicate,
missing, unmeasured, unresolved and partial reviews fail. A measured zero
depth remains a screen failure. Definitive bounds may supply decisions with
unknown counts. Passing candidates retain their prior relative order. The
prospective seal binds priorities, policies and review summaries as well as
the three arm tables. The independent technical audit must still verify read
measurements, policy decisions, completeness and both directions of change
against the raw sources. Stop on any discrepancy.

## Read the outcome

Each ALT belongs to exactly one of four stages. It was never generated, was
filtered, passed below the review cutoff, or reached review. The report gives
all label counts in each stage by specimen and pooled. For P assessed positives,
T reviewed positives, U unknown labels and V reviewed unknowns, assessed
recall is T/P. Unknown reviews consume slots. The sensitivity calculation
assigns unknowns adversarially or favorably within each arm and reports
T/(P+U−V) and (T+V)/(P+V). These are separate scenarios per arm. They do
not form a paired confidence interval. Undefined ratios are JSON null.

The primary contrasts are specimen-level assessed recall differences against
the caller and count screen, summarized by their median. The pooled ratio is
descriptive. Exact fractions avoid rounding at the proposed margin. A zero
positive denominator in any specimen makes both contrasts unassessable.
A negative median is adverse, zero is null, and positive is descriptive.
The overall outcome takes the least favorable contrast. These signs alone
cannot establish superiority or equivalence.

For n independent identically distributed specimen pairs per comparison,
sort differences from smallest to largest. Choose the largest k for which
the fair-binomial probability of fewer than k successes in n trials is at
most 1/80. Use one-based endpoints k and n+1−k. At a population median each
tail has error at most 1/80. Summing four tails across two comparisons gives
at least 95% simultaneous coverage, allowing ties. With fewer than seven
specimens there is no finite sample endpoint pair by this rule. Report cases
only. Neither multiple ALTs nor correlated requests count as independent units.

The proposed continuation criterion requires both lower endpoints strictly
above 1/100, a defensible unknown-label sensitivity analysis, complete
technical checks and independent review of the design and execution. Freeze
that margin with the study team before enrollment. Publish eligible aggregate
null, adverse, inconclusive and failed outcomes under the approved plan.
The CLI authorizes no promotion. Independent replication, elapsed review
effort and deployment remain separate gates.
