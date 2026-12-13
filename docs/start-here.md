# Your first review with Rosalind

**Can a stricter filter change which candidate passes even if the pass count stays the same?**
Try this with four invented positions. You can inspect every decision and
change the question without installing Rosalind or supplying sequencing data.

[Read the executed notebook](../examples/second-look.ipynb) · [Build a statistic](../examples/second-look-builder/README.md) · [Use a real panel](../research/second-look/README.md#work-from-your-own-evidence)

## Get the preview

[Download ZIP](https://github.com/logannye/rosalind/archive/refs/heads/codex/scientist-preview.zip),
unzip it and open a terminal in the folder containing `README.md`.
For a visual introduction, open `web/index.html` in your browser and toggle
the quality filter. It works offline. Git users can instead run

```sh
git clone --depth 1 --single-branch --branch codex/scientist-preview https://github.com/logannye/rosalind.git
cd rosalind
git rev-parse HEAD
```

Record the commit ID alongside any result you keep. The branch can change.
For a fixed copy, replace `refs/heads/codex/scientist-preview` in the ZIP URL
with the full commit ID. The published stable package predates this preview.

## Run and check

Use Python 3.11 or newer. The walkthrough and builder run with the standard
library. Use `python3.12` in place of `python3` if that selects the right
interpreter. For Windows, try `py -3.12`. The shell examples use macOS or Linux.

<!-- smoke:second-look -->
```sh
python3 scripts/second_look.py demo --out my-review
python3 scripts/second_look.py check my-review
```

Expect **36 panel decisions and 18 ordered answers**. Open
`my-review/panel/report.html` locally. The first screen requires two alternate
observations and an alternate fraction of at least one half. The next screen
keeps those requirements and raises the quality floors. At position 1,
support rises from 2/5 to 2/2. At position 2, it falls from 2/4 to 0/2.
Comparing the number of passing candidates alone hides both changes.

| File under `my-review/` | What to look for |
|---|---|
| `panel/decisions.tsv` | Four positions × three alternatives × three policies. Find `gained` and `lost`. |
| `revisit/decisions.tsv` | Six requests × three policies. Request 6 repeats request 1 intentionally. |
| `revisit/gaps.bed` | Two zero-based, half-open intervals. Position 4 needs extra detail under one rule. Position 5 was never measured. |
| `archive/manifest.json` | The sample is `SYNTHETIC`. The archive identity is also printed during capture. |
| `example.json` | Completed walkthrough inventory. `check` verifies it and compares the tables with known answers. |

Positions in the decision tables are **one-based**. A zero at position 3
means the site was measured and had no callable reads. A dot means an exact
count is unavailable. Sometimes bounds settle the decision even then.
`unresolved` means there is still a question to answer. Never turn it into
a failure or remove it from a denominator.

## Change one rule

The third rule asks whether a single observation would suffice. Remove it
from a **copy** and ask about the original panel again.

<!-- smoke:two-rules -->
```sh
head -n 3 my-review/policies.tsv > two-rules.tsv
python3 scripts/second_look.py compare my-review/archive --policies two-rules.tsv --require-complete --out revised-review
```

Open `revised-review/report.html`. All 24 decisions are settled. Some counts
still have bounds. The panel covers the four original positions only.
The missing fifth position in the separate request list remains unmeasured.
For your own work, save the trusted archive SHA-256 separately when capturing
and supply `--expect` with it when comparing.

## Build on the results

```sh
python3 examples/second-look-builder/demo.py
```

This checks a small Python analyzer against a [handworked table](../examples/second-look-builder/expected.tsv).
[Change one function](../examples/second-look-builder/README.md#change-the-calculation)
to calculate your own statistic. The reader preserves order, uncertainty
and duplicates. To analyze the review you just made, substitute the digest
printed by `demo` for `ARCHIVE_SHA256` below.

```sh
python3 examples/second-look-builder/analyze.py my-review/revisit \
  --candidates my-review/requests.tsv --policies my-review/policies.tsv \
  --expect ARCHIVE_SHA256
```

## Where to go next

| I have… | Next step |
|---|---|
| A named-sample v5 evidence table and receipt | [Plan and pack](../research/second-look/README.md#work-from-your-own-evidence). BAM readback has additional dependencies. |
| Aligned reads and a reference | [Install the native source preview](installation.md) and [measure a panel](researcher-quickstart.md). |
| A changed list or several specimens | [Review requests, count the cohort and audit the answers](../research/second-look/REVISIT.md). |
| An idea for a new read-level statistic | [Build a native analyzer](builder-quickstart.md) with a conformance check. |
| A different measurement problem | [Try the survey nights example](../research/second-look/ASTRONOMY.md) on synthetic observations. |
| A sequencing core deciding whether to adopt | [Compare the five local alternatives](../research/second-look/REPEAT_CHECK.md). [Rehearse a private study](../research/second-look/FIELD_TRIAL.md) including your incumbent. |

Run `python3 scripts/second_look.py --help` to list commands. Use
`python3 scripts/second_look.py revisit --help` for the accepted inputs.

## If a run stops

| Symptom | Recovery |
|---|---|
| Cannot open `scripts/second_look.py` | Check the branch and run from the unzipped repository root. A single downloaded script lacks its modules. |
| Output already exists | Use a fresh output name and keep the previous run. Pass the same new name to `check`. |
| A checksum changed | Preserve the original files and compare to a trusted copy. Edit a duplicate, then rerun into a new folder. |
| Exit 2 | Read the indicated path or field. Correct the input or install the dependencies for the chosen command. |
| Exit 3 with `--require-complete` | Inspect the saved partial report and BED. Supply the missing measurements or report unresolved cases. |

**Keep research records local.** Run real studies in an approved private
location outside the checkout. A digest can detect a changed artifact when
you have a trusted original. It cannot establish sample origin, permission
or scientific validity. Share only synthetic examples in
[bug reports](https://github.com/logannye/rosalind/issues/new?template=bug_report.md).
You can also [express interest in testing](https://github.com/logannye/rosalind/issues/new?template=design_partner.yml)
using a general workflow description. Both forms are public. Omit private
receipts, sample names, paths, contact information and study results.

## Source map for offline readers

The [launcher](../scripts/second_look.py) uses the [panel commands](../research/second-look/review.py),
[archive reader](../research/second-look/archive.py), [screening rules](../research/second-look/screening.py),
[report](../research/second-look/report.py), [request reader](../research/second-look/revisit.py),
[example rules](../research/second-look/demo.tsv) and [requests](../research/second-look/requests.tsv).
For deeper work see [capture](../research/second-look/capture.py),
[scheduling](../research/second-look/schedules.py), [schedule validation](../research/second-look/validate_schedules.py),
[cohorts](../research/second-look/cohort.py) and the [field study scorer](../research/second-look/field_trial.py).
The [visual example](../web/index.html) is self-contained. The [builder](../examples/second-look-builder/README.md)
uses the same decisions. See [contributing](../CONTRIBUTING.md) to run the checks.
