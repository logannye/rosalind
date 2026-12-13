# How many observing nights survive a stricter quality cut?

Second Look's astronomy prototype tests one narrow question on synthetic data.
An analyst starts with a target list, recorded visits and detections associated
with those visits. A revised rule can change the minimum accepted score and
the number of qualifying nights. Count each target once per policy and each
observing night at most once per target.

## Acceptance test

For the [synthetic survey](sky-example/), compare every target and rule against
a direct SQLite query and a simple saved detection table. A mismatch in even
one observed count, qualifying count, missing state or decision fails the
comparison. Repeat offline with only the saved nightly maxima and new rules.
Refuse looser score floors, invalid input, repeated identifiers and a changed
archive when a trusted digest is supplied.

The fixture includes six targets. T-A qualifies on three nights at 500 and two
at 800. T-B has three high scores but they all belong to one night. T-C has
only a saturated detection and a subthreshold score. T-D has no visit and T-E
has a visit with no detections. T-F has three nights at 900, including two
visits separated by one second on opposite sides of the noon boundary.

This is a development exercise. No survey partner, validated quality model
or independent instrument pipeline is represented.

## Try an offline review

From the repository root, use Python 3.12 with the standard library and SQLite.
The [command](astronomy.py) shares JSON validation and hashing with
[archive.py](archive.py). It does not require a native Rosalind build.

```sh
cd research/second-look
work=$(mktemp -d)
python3.12 -B astronomy.py check sky-example --policies sky-example/policies.tsv
python3.12 -B astronomy.py pack sky-example --out "$work/sky.json"
cp sky-example/policies.tsv "$work/revised.tsv"
python3.12 -B astronomy.py compare "$work/sky.json" --policies "$work/revised.tsv" \
  --expect dfe5011bdaad8e905db081a9551958410a0b65fe6f74694dd7219a8afdafbcc4
```

`--expect` pins the original example's archive identity. For another capture
use the digest returned by its successful `pack`. Try changing the 800 in the
copied policies file to 900. Comparing only reads the archive and rule file.
It does not need the input directory. JSON goes to standard output, with one
row per target per policy in ASCII target order then policy file order. A
successful run can still say `partial` when a target has no visits. Errors go
to standard error and return a nonzero status.

## Interpret the result

The example's 13 visits span 11 distinct target–night pairs. The columns below
give counts of qualifying nights. An asterisk marks a passing count.
The first three policies require three nights. The last needs just one.

| Target | Nights observed | Initial ≥500 | Stricter ≥800 | High ≥900 | Single ≥900 |
|---|---:|---:|---:|---:|---:|
| T-A | 3 | 3* | 2 | 1 | 1* |
| T-B | 2 | 1 | 1 | 1 | 1* |
| T-C | 2 | 0 | 0 | 0 | 0 |
| T-D | 0 | — | — | — | — |
| T-E | 1 | 0 | 0 | 0 | 0 |
| T-F | 3 | 3* | 3* | 3* | 3* |

T-D stays in the denominator with `decision=unmeasured` and
`qualifying_nights=null`. The archive retains T-E's visit even though it
had no detection. T-E's count is zero. Neither outcome establishes the absence
of an astronomical signal.

## Measurement contract

Use the exact headers in [sky-example](sky-example/). Each ASCII TSV has a
unique first-column ID per row, up to 64 characters starting with a letter or
digit and continuing with letters, digits, underscores, periods or hyphens.
Identical repeated IDs and conflicting IDs both fail. Reconcile retries before
capture. Input files are limited to 1 MiB each and archives to 16 MiB.
The example assumes complete inputs frozen for the whole command.

| File | Meaning |
|---|---|
| [targets.tsv](sky-example/targets.tsv) | Complete inventory of 1–5,000 requested targets. |
| [visits.tsv](sky-example/visits.tsv) | One observed target and exposure per ID, with a valid UTC time in 2000–2099 at whole-second resolution. Only the synthetic DEMO camera and r band qualify for this prototype. |
| [detections.tsv](sky-example/detections.tsv) | Each detection links to one known visit. Multiple detections can share a visit. Scores run from 0 to 1,000 integer thousandths. Only `clean` survives the veto. Both `masked` and `saturated` are excluded, regardless of score. |
| [policies.tsv](sky-example/policies.tsv) | One to 64 rules, with score minimum 500–1,000 and distinct-night minimum 1–99,999. Both thresholds are inclusive. Use decimal integers without signs or leading zeros. |

An observing night is the half-open interval from noon UTC through the instant
before the next noon UTC. Its label is the date on which it starts. These
time and quality conventions define this synthetic survey only.

## What carries over

At capture, start a record for every target and a slot for every visited
night. Keep the largest clean score at least 500 for each slot. Keep a null
slot when none qualifies. At any allowed threshold, at least one detection
qualifies that night exactly when the stored maximum reaches the threshold.
Thus one score suffices even when the question changes after capture.
A simple total would lose the distinction between three detections on one
night and three detections on three nights. Retaining only targets that
originally passed would also lose T-B when the night requirement falls to one.

For T targets, V visits, D detections, N distinct target–night pairs and P rules,
building the grouping takes expected O(T + V + D) dictionary work before key
sorting. The grouping retains O(T + N) entries. Offline review sorts targets
and scans each slot once per policy, taking O(T log T + P(T + N)) work and
producing T × P rows. This Python prototype also holds raw tables during
capture, materializes results and serializes JSON in memory. File size limits
do not guarantee a process memory limit.

## Replay and boundaries

The versioned archive binds the measurement profile, targets, nightly slots
and SHA-256 of each raw file. Its digest covers canonical JSON excluding the
digest field. A trusted digest can detect a changed capture. It cannot identify
the author or detect an incomplete survey upstream. The review separately
identifies the exact policy file. Corrected detections, a changed instrument,
a new veto or different night boundaries require fresh inputs and a new
capture. Use a new output path after failure. The command refuses overwrites
and cannot recover a partially written archive. Raw and archive snapshots
must remain immutable during a run. There is no concurrent update protocol.

Run `python3.12 -B -m unittest -v test_astronomy` in this directory.
The local fixture matched all 24 ordered rows for both methods against the
direct SQLite 3.50.4 query. That query uses left joins to preserve targets
and visits, shifts UTC timestamps inside SQL and counts distinct dates.
The simpler comparison retains a separate visit inventory and one row per
clean detection in memory, then filters and deduplicates days per rule.
All three methods share input parsing. The tests also specify expected
results directly, hide the original files, submit a new query, change and
delete detections, and reject a deliberately wrong night boundary. A finite
grid of 125 three-visit histories and 18 rules matched on 2,250 rows per
method. These checks cover the example and generated cases only.

**Stop at the grouped table.** It fully answers this question. It cannot
recover mean brightness, individual detections or new source associations.
This exercise gives no evidence for a general-purpose interface, lower
end-to-end cost or real survey utility. S09 still requires an approved recurring
task with an independent domain scientist, comparison against the group's
own workflow and evaluation of the actual burden of retaining the data.
