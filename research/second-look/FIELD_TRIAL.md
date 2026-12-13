# Can a team answer the next question without reopening its data?

S04 is an **unrun field study**. This local research tool registers the comparison,
prepares a replay sheet and scores recorded work. The example has invented
timings. No group has established faster work, adoption or scientific benefit
through this tool. Keep the current workflow until independent evidence supports
a change.

## A five-request rehearsal

From the repository root, use Python 3.12 with the standard library. The demo
creates editable examples of all five input files. The optional sheet contains
the six scheduled runs per eligible request in the intended order.

```sh
set -eu
tool=research/second-look/field_trial.py
work=$(mktemp -d)
study="$work/study"
python3.12 -B -S "$tool" demo --out "$study"
registration=$(python3.12 -B -S "$tool" register "$study")
lock=$(python3.12 -B -S "$tool" freeze "$study" --registered "$registration" \
  --out "$work/lock.json")
python3.12 -B -S "$tool" sheet "$study" --lock "$work/lock.json" \
  --expect "$lock" --out "$work/blank.tsv"
python3.12 -B -S "$tool" score "$study" --lock "$work/lock.json" \
  --expect "$lock" --out "$work/report.json"
```

**Expected result** is one verified offline completion among three eligible
requests. The five arrivals include one pilot and one out-of-scope specimen.
One successful retry needed help and source access on its first attempt.
A different review required exact counts and accessed the source. Parquet has
one missing outcome, fixed answers have one incomplete outcome and full joint
counts have one timeout. The scorer withholds paired time comparisons.
Inspect `arms`, `by_condition` and `holds` in the report.

## Run independently at each site

1. **Establish authority first.** The rehearsal needs no research records.
   Permissions for field use are unresolved. Each site must document its own
   oversight, data rights, participant and staff protections, permitted linkage,
   consent or waiver, access, retention and withdrawal process before collection.
   Log the worker's role and the person waiting locally where authorized. Keep
   names, links to identities and free text out of these tables. Never use
   individual timing records for personnel appraisal.
2. **Register before observing demand.** In a fresh directory put only
   `protocol.json` and `development.tsv`. Pin the trusted Second Look code
   as described below. Run `register` and record its digest,
   actual files, command and date with the independent custodian. The digest
   covers the analyzer, plan and development roster. Archive the external plan
   and method recipes with their SHA-256 values. The site must independently
   check their content and timestamps.
3. **Enroll and freeze.** Have the custodian log the first N consecutive permitted
   requests in `requests.tsv`, including one-offs, new positions, exact-count
   needs, unavailable sources and exclusions. Keep the storage builders blind
   to subsequent requests when recording captures. Freeze before revealing
   the replay. Pass the previously recorded registration to `freeze`, required
   in field mode. Record its printed SHA-256 and lock file independently.
   Retrieve the original pins each time. Regenerating pins after an edit
   defeats the separation.
4. **Replay.** Run `sheet` with the frozen inputs. Start `attempts.tsv` from this
   sheet and record `captures.tsv` separately. Use a single analyst at a time
   and log every run and retry. Keep the complete original ledgers, timings,
   denied-access records and audit receipts privately. Record their digests
   before scoring. No filtering to the best run.
5. **Check and score.** Independently check the answer artifacts below. The
   custodian runs `score` once, verifies the counts against the source queue and
   records the exact report bytes and analyzer revision. Invalid claims exit 2.
   Keep the failed evidence and correct transcription errors from the original
   records. Never infer success from an interrupted write. Use new paths.
   Missing work is an outcome. Never remove the request from enrollment.

The commands operate locally. Choose an access-controlled directory outside
shared or synchronized storage. Files created by the tool use mode 0600.
The lock and blank sheet are private. The report contains aggregate counts
and resource totals without IDs, row digests or paths. Small cells and unique
times can still identify a case. Restrict logs and backups too. Apply independent
disclosure review before sharing anything. Do not pool individual records here.

## Prespecify the test

Use the generated protocol as the exact schema. Set `cohort` to `field`.
Freeze `target_requests` from 1 to 100000 including exclusions, `timeout_ms`
per attempt and `retry_limit` from 0 to 10 extra attempts. Use lowercase
64-digit SHA-256 values. Pin the external plan in `plan_sha256`, including
the intake start and stop window, eligibility, worker training, hardware,
cache reset, concurrency, access rules, timing and byte counters, independent
oracle, randomization or blocking, budgets, permitted fallback and exact
analysis. Include the exact capture settings, quality floors, native build,
environment and dependency versions in the external plan. Include configuration
and executable identity in each comparator recipe.
If enrollment stops short, preserve the shortfall and report infeasibility.
Do not shrink N to clear a gate.

Before collecting field evidence, the independent custodian runs this command
in the trusted frozen repository and records its output in
`protocol.json` as `methods.second_look`.

```sh
python3.12 -B -S research/second-look/field_trial.py recipe
```

This pins the SHA-256 of the versioned S06 review and audit source inventory,
including the direct traversal oracle. Use the actual checkout to be tested.
The field scorer derives the same digest from the audit's producer map and
checks the review's exact subset for an offline or recount run. It rejects
a different registered method, even if the audit itself is intact. Do not
derive the preregistration pin from a field result. The pin covers these
Python sources only. The custodian must separately verify runtime configuration,
actual execution, capture provenance, native dependencies and authorization.
A digest alone cannot authenticate those facts.

Use a separate pilot to estimate variability and the fraction of independent
specimens among requests. Justify N for the 25% target and required precision
before freezing. First check that a known delayed archive read increases the
timer and that an already saved answer needs no access. Use one unrelated
donor per specimen. Group every related request, aliquot, family, prior use
and replicate in the separation audit. Retain one stable local token per
specimen and check aliases outside the tool. Include HG002 and all calibration
cases in the development inventory if exposed. Exclude known related cases.
Missing access history leaves independence unresolved.

Give each method identical requests, information available at capture, output
requirements, resources and pilot tuning opportunities. Freeze the six
distinct `methods` recipes under these exact keys.

| Key | What to run |
|---|---|
| `second_look` | Frozen capture choice and S06 ordered revisit, including any gap fills |
| `incumbent` | The site's strongest current supported workflow, including its existing caches |
| `exact` | Fresh extraction and calculation on every request |
| `fixed` | The presaved answers available before the new questions |
| `parquet` | Checked columnar evidence with the same information and decision rules |
| `full_joint` | Complete joint counts over the original capture scope |

Use the agreed fallback for each arm when its saved data cannot answer. Charge
all fallback work and mark any original-data access. Reset transient caches
as specified for each arm. Preserve only its own previously authorized outputs.
The schedule rotates the six arms one place left for each successive eligible
request within each source and cache condition. This balances positions over
full cycles. Record residual imbalance, carryover and interruptions.

## Local TSV files

Use UTF-8, tabs and the headers from `demo`. Use unsigned decimal integers
without leading zeros. IDs are 1–128 ASCII letters, digits, dots, hyphens or
underscores, starting with a letter or digit.

- **development.tsv** has one `specimen` column. Include the pilot and every
  previously exposed specimen. An empty roster cannot establish separation.
- **requests.tsv** has `request day specimen eligibility source cache counts off_panel
  archive_sha256 candidates_sha256 policies_sha256`. Number arrivals from
  one. Use nondecreasing study days. Eligibility is `held_out`, `development`
  or `out_of_scope`. Use dots after eligibility for excluded rows. A held-out
  specimen has a fixed original-data location (`local` or `archive`), cache
  (`cold` or `warm`) and S06 parent archive identity. Set counts to 1 for
  exact revised counts, 0 for decisions only. Mark off_panel as 1 if any
  requested position falls outside the original inventory, otherwise 0.
  Independently compare against the parent inventory before replay. Keep the
  same flag for the same parent and ordered candidate file even after adding
  an extension or changing policies. Pin the actual ordered candidate and
  policy files. A request is the complete list under every required rule.
- **captures.tsv** has `specimen arm status elapsed_ms active_ms stored_bytes
  bytes_read`. Enter one `ok` or `failed` capture per eligible specimen and arm.
  Record true zeros for an arm needing no preprocessing. Charge extraction,
  verification and preparation once. Record retained bytes over the agreed
  lifecycle, including extensions and indexes. Also count input bytes read
  during capture. Missing rows stay missing. Preserve a failed capture and its
  costs even when a fallback succeeds. A verified fallback following capture
  failure must record `source_open=1` on the successful attempt and provide
  the usual verification receipt. The success counts toward completion.
  Capture failure still blocks paired time comparisons.
- **attempts.tsv** has `request arm attempt status elapsed_ms active_ms wait_ms
  bytes_read source_open assisted proof_sha256`. Start each arm at attempt 1.
  Keep retries consecutive. The time boundary runs from offering work through
  a usable checked answer or final failure. Include access queue, transfer,
  fallback, verification and recovery. Charge retry delays once. Use a monotonic
  clock. Active and passive wait time are disjoint subsets of elapsed time.
  Use consistent observed read-byte counters including checks and retries.
  Mark source access anywhere in the attempt, even local hashing, with 1.
  Mark any help with 1. Otherwise use 0. Only `verified` gets a receipt digest.
  For `wrong`, `timeout`, `failed`, `incomplete`, `rejected` or `unchecked`
  use a dot. Omit unattempted rows. A header alone records no observations.

Stop on a wrong certain decision, unsupported measurement, dropped row, wrong
sample or incorrect count. Mark it `wrong` and preserve the rest as missing.
Do not retry a wrong or verified answer. A partial result with no false claim
is incomplete. Use unchecked when the independent check is unavailable.
An answer requiring exact counts cannot be verified with bounds alone.

## Verification receipts

In field mode put each final verified result's checks under
`STUDY/checks/REQUEST/` using its integer request number. Perform blinded
independent scoring separately from timed work, with no feedback to the
workers. Routine in-workflow checks remain timed. The independent oracle's
later source read is outside the user's offline decision.

For Second Look preserve [the S06 result and raw replay audit](REVISIT.md#audit-a-saved-result).
Place `summary.json`, `decisions.tsv`, `gaps.bed`, any emitted `delta.json` and
the separately produced `audit.json` together. Use the SHA-256 of `audit.json`
as proof. Start from the frozen parent and reuse the latest verified extension
for that specimen. The scorer checks identities, output hashes, completeness,
ordered extension lineage and whether a recount was disclosed. A verified
off-panel review must include a recount or use an earlier verified extension.
A recount may instead be needed for an in-panel quality change. This consistency
check cannot establish original coverage on its own. Audit generation
requires authorized source access and the S06 dependencies. The scoring tool
reads receipts without opening the original alignments.

For each verified comparator, the independent checker supplies `ARM.json` and
records that file's SHA-256 as proof. Use these fields.

| Fields | Values |
|---|---|
| `format`, `arm`, `method_sha256` | `rosalind.field-match.v1`, arm key, corresponding frozen recipe digest |
| `request`, `specimen`, `require_counts` | Integer ordinal, frozen token, JSON boolean |
| `archive_sha256`, `candidates_sha256`, `policies_sha256` | Same scope and task identities as enrollment |
| `reference_sha256`, `answer_sha256` | Independently computed digests of the full normalized expected and actual answer |

Freeze normalization before enrollment. Preserve order, repeated candidates,
identity, REF and ALT, policy, measurement, decision, transition and required
counts. Verify any extra certain claims separately. All verified comparator
digests for the same request must agree with one common reference. These
receipts detect substitutions relative to trusted inputs. They do not prove
the checker was independent or that logs, clocks or access flags were honest.

## Interpretation and stopping

Count every eligible request in every arm. One offline completion requires a
verified final answer and no original-data access across any attempt. Report
unassisted completion separately. Outcomes count requests, attempts count
runs. A recovered failure remains charged. Resource totals cover observed work
only. Missing runs are never zero-time wins. Compare the `local` and `archive`
strata separately under each cache condition.

Require complete verified coverage and capture accounting in all arms before
calculating paired time differences. For each independent specimen sum capture
and all attempt times. For each comparator compute one minus the ratio of
Second Look time to comparator time. Use the median across specimens. Fractions
are exact strings. For n independent identically distributed specimens choose
the largest k with fair-binomial lower tail through k−1 at most 1/200. Use
sorted savings at ranks k and n+1−k. Ten tails across five comparisons give
at least 95% simultaneous median coverage within one site. Fewer than eight
specimens yield no finite interval here. Correlation and an unrepresentative
sample can invalidate inference. Report descriptive cases only when assumptions fail.

Advance to independent review only for at least 25% median saving against
**every** rival, every lower endpoint above zero, strictly more offline
completions than the incumbent, no Second Look assistance and no increase
in total active time against the incumbent. A tie keeps the incumbent.
Review storage, byte costs, failures, selection and site-specific conditions
before considering investment. The scorer never authorizes promotion.

Require two independent groups and separately observed useful return after
30 days. Replaying requests alone cannot establish demand, adoption or
scientific value. Retain adverse, null, incomplete and unsuccessful studies.
For a separate review-load endpoint see [the impact protocol](IMPACT.md).
