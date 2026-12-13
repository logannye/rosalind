# Rosalind · Scientific development strategy

**Decision record · 12 December 2026**

[Delivery milestones](ROADMAP.md#s--reanalysis-under-resource-constraints) · [Try Second Look](../research/second-look/README.md) · [Measured results](../research/second-look/RESULTS.md)

## The job to win

A sequencing core finishes a study. Months later the investigator revises the
candidate list or the rules for counting supporting reads. The analyst needs
to show which conclusions survive, which change, and what still requires a
return to the original data. The core director wants fewer repeat jobs and
less staff time spent reconstructing past analyses.

Build for this exchange first. An analyst should leave the first analysis
knowing **what they can answer later**. They should be able to complete the
next one locally, or give the data custodian a precise request for missing
evidence. The principal measure is the fraction of consecutive real follow-up
requests answered correctly and completely without reopening the original
alignments. Count a request with one unresolved result as incomplete.

This audience is a product hypothesis. Measure it with the existing
[adoption kit](adoption-validation.md). A team whose questions never change
may be better served by a fixed table of counts. A one-time request with
fast local access may be best served by a fresh indexed read.

## Carry the time–space idea through the whole study

[Williams's simulation result](https://arxiv.org/abs/2502.17779) inspired the
original exploration. Its space bound concerns simulated computational time.
It supplies no memory ratio, latency or feasibility guarantee for genomic
data. The practical hypothesis is that knowing the question can tell us which
intermediate information we can discard, and which work we can avoid repeating.

| At this point | Let the user decide | Have the engine decide | Never change silently |
|---|---|---|---|
| During extraction | Available RAM, temporary storage and required measurements | Windows, workers, repeated reads, eventually bounded spill | Eligibility, observation unit, count and order |
| Before archiving | Questions worth preserving, storage and permitted future source access | Which positions need more than summaries | Measured region, identity and scope of the promise |
| During reanalysis | A revised screen, need for precise counts, permission to reopen sources | Reuse exact data, establish a decision from bounds, or explain missing evidence | Difference between zero, unmeasured and unresolved |
| Across a cohort | A fixed set of specimens and an aggregate or individual question | Which remaining measurements can affect that answer | Sample identities, missingness and denominators |

### A concrete design decision from the first implementation

The [development check](../research/second-look/RESULTS.md) favors retaining
joint counts where any alternate appeared at least once for this particular
family of questions. It answered all five policies. Selecting exactly the
positions needed by these known questions saved only 187 additional bytes.
Keeping a little more information buys an answer for **any** later supported
positive ALT-count minimum, given unchanged observation rules and the same
or higher quality floors. This is a statement about pass/fail decisions.

The reasoning is simple. A position with no alternate observations cannot
acquire them by discarding observations. At positions with alternate support,
the archive stores the joint counts needed to repeat the screen. Keep every
base at those positions, including reference observations. Removing a reference
observation can raise the alternate fraction. Preserving only the initially
passing results would miss some later gains.

Recheck this decision on dense and deep data. When almost all positions need
detail, a single dense scan may be cheaper. When fixed questions are known
forever, store their answers directly. Preserve compatibility with ordinary
columnar storage so the scientific contribution can be tested independently
of the file format.

## What to build, in order

The [machine-readable backlog](roadmap.json) names owners, dependencies and
checks. The S milestones are an experimental workstream. The existing release,
cohort and adoption requirements remain intact. Do not treat a research
script as a published CLI, change the frozen 0.5 candidate or wait on
participant recruitment to close unrelated release work.

| Stage | What a scientist gets | Investment decision |
|---|---|---|
| S01–S03 · implemented in source | A working planner, several capture choices, a relocatable archive and a readable offline report. The optional focused table preserves all rows for any potentially interesting ALT. | Repeat the native bridge in CI and review the first independent installation. Keep exact measurements and certain decisions distinct. |
| S04 · validation | Two groups replay their own recurring work. Every unfinished question and every return to raw data is visible. | Test whether complete reviews save meaningful time before investing in a new storage engine. |
| S05 · execution | A plan comparing one-pass capture with bounded revisits under a declared memory budget. | Select a schedule by measured cost within a validated workload range. Refuse unsupported budgets. |
| S06 · new questions | Submit a revised list, retain its order, distinguish missing measurements from zero support, request just the gaps and reopen the completed review. | Require the same answers as clean recomputation and preserve the original archive. |
| S07 · cohorts | Ask which samples support a candidate, which changed and which were never measured. | Build on C01–C10 and compare against the simple saved reducer and checked Parquet. |
| S08 · scientific benefit | Find out whether reanalysis recovers more independently assessed variants at the same review workload. | Continue only if the benefit survives a new evaluation with a frozen comparator. |
| S09–S10 · transfer | Apply the same reasoning to one independent field, then let outside developers contribute methods. | Introduce a general interface only if two independent implementations actually share useful guarantees. |

### Decisions after implementing the research prototypes

- **Use dense capture selectively.** [The schedule experiment](../research/second-look/SCHEDULES.md)
  found a dense advantage on one familiar panel and no advantage for sparse
  capture. Keep per-position capture as the existing default. The Python
  planner limits joint cells and fetches. Whole-process limits and the native
  single-pass comparison remain open.
- **Keep the denominator visible.** [Ordered reanalysis](../research/second-look/REVISIT.md)
  resolved 58 gaps in 10,000 positions, retained the original inventory and
  agreed with fresh screening on 150,000 questions. Start with that workflow
  in S04. Track whether users need exact counts, which were available on only
  82,266 of those questions. A Python roster exercises the aggregate semantics
  while the native C milestones remain separate.
- **Keep the checked Parquet comparison.** On the [three-request development
  workload](../research/second-look/REPEAT_CHECK.md) the selective archive used
  fewer bytes, but checked Parquet answered faster with the same decisions.
  Use the [private field protocol](../research/second-look/FIELD_TRIAL.md)
  to compare both with actual costs, failures and the incumbent at each site.
- **Measure what reaches the reviewer.** The [impact protocol](../research/second-look/IMPACT.md)
  can expose a tie or loss under a fixed number of review slots. Independent
  specimens, assessor time and an independently selected caller are still needed.
- **Keep the shared code small.** A [grouped astronomy table](../research/second-look/ASTRONOMY.md)
  sufficed on the synthetic survey. Share [replay checks](../research/second-look/REVISIT.md#audit-a-saved-result)
  for evidence, order and uncertainty. Keep scientific units and calculations
  local to each discipline. Require independent reuse before proposing an SDK.

### Next experiment for the engine team

Use the same original BAM and reference, same field and sample identities and
same selected questions for three schedules. Compare full detail everywhere,
per-tile joint accumulation followed by selective retention, and summary-first
capture with grouped indexed revisits. Test scarce versus ample RAM, sparse
versus contiguous targets, and ordinary versus high-depth data. Charge
planning, reference checks, full-file hashing, duplicate decode, scratch,
output and recovery. Trace actual input bytes and maximum simultaneous
process-tree memory. Enforce a process limit externally when testing hard
ceilings. The current native contract is [cooperative](../CONTRACT.md) and
the research Python process has no guaranteed cap.

Freeze the candidate before measuring new inputs. Verify all eligible
observations and decisions against an independent traversal at each admitted
budget. Failure injection must cover partial manifests, wrong samples,
mutated indexes and stale extensions. Never select a faster plan by dropping
observations, assignments or failed runs. On a tie, use the simpler schedule.

### Scientific and adoption gates

1. **Observe demand.** Record consecutive permitted requests within each
   group, including one-offs, missed targets and requests for exact revised
   counts. Identify the incumbent, the person waiting and actual queue or
   access delays. Keep all sensitive records within the group's controls.
2. **Freeze the comparison.** Reserve new specimens and their related
   requests together. Use a separate pilot for variance and sample size.
   Replay requests in their original order. Give each approach only the
   information available when it would have made the storage choice. Include
   fixed answers, fresh extraction, checked Parquet with identical decision
   logic, full joint data and the team's workflow. Balance order within cache
   conditions. Analyze local and archive-dependent work separately.
3. **Make correctness decisive.** Stop on a single wrong certain answer,
   wrong sample, lost requested row, or unsupported inference reported as
   measured. Validate both directions of change. Compare full requested
   coverage and report timeouts, assistance, incomplete and rejected jobs.
4. **Measure value.** Report correct offline completions over all requests,
   total cost including capture, active analyst minutes, time to a verified
   answer, bytes stored and bytes read. Proposed threshold for scaling up
   is at least a 25% reduction in median elapsed time against the strongest
   matched workflow, no loss of completion, and a paired 95% interval
   excluding no improvement. Pair by independent specimen and retain related
   requests together. With too few independent groups, report separate case
   studies. Observe two teams returning for useful work after 30 days.
5. **Separate measurement from discovery.** The prior
   [threshold-transfer study](https://github.com/logannye/rosalind/blob/70af512ecb803baa61b79abcf68ccb6d42cb990f/research/threshold-transfer/CONTINUATION_RESULTS.md)
   shows why the entire regional denominator matters. Evaluate losses before
   candidate selection separately from exclusions after screening. Include
   unknown labels, assessable truth variants, false reviews and missed
   candidates. A technically exact screen does not establish biological truth.

## A test beyond genomics

Seek an independent **observational astronomy** group that has
repeated quality-cut revisions. A survey analyst could ask whether each source
still has at least three qualifying detections on distinct nights. Retain
the complete source inventory and the original number of distinct nights.
Sources with fewer than three cannot pass a stricter detection-quality cut.
For the rest, if the only allowed change is a minimum accepted score, the
maximum qualifying score per source per night is enough to count qualifying
nights exactly. A request for mean brightness, detections from another
instrument or a changed source association needs different evidence.

Compare an implementation supplied by the domain group with a fresh scan,
their normal table pipeline and simple grouped maxima. Require explicit units,
night boundaries, duplicate handling and missing observations. If the grouped
table suffices, publish the recipe and stop there. The shared research question
is how to describe a family of future requests and verify the sufficiency of
retained measurements for that family. Only the synthetic example has been checked.
