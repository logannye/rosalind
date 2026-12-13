# Build an analyzer from a saved review

**How much does support for each candidate change across screening rules?**
This example calculates a range for the number of passing rules and, where
the data allow it, the lowest and highest observed ALT fractions. You can
change the calculation without opening the BAM or implementing read filters.

## Run the example

From the repository root, use Python 3.11 or 3.12. No package installation,
Rust build, network access or sequencing files are required.

```sh
python3 examples/second-look-builder/demo.py
```

[The demo](demo.py) creates a temporary synthetic archive, runs the public
[revisit command](../../research/second-look/REVISIT.md) and checks all six
output rows against [expected.tsv](expected.tsv). It prints the table and
removes its temporary files. The input is an ordered list of
[requests](../../research/second-look/requests.tsv) and
[three policies](../../research/second-look/demo.tsv).

| Request | Candidate | Passing policies | ALT fraction | What to notice |
|---:|---|---|---|---|
| 1 | toy 2 A→C | 1 of 3 | 0 to 1/2 | Raising quality floors removes both C observations. |
| 2 | toy 1 A→G | 0 of 3 | 0 to 0 | Reads cover the position. None support G. |
| 3 | toy 3 A→C | 0 of 3 | Undefined | Original callable depth was zero. |
| 4 | toy 4 A→C | 0 to 1 of 3 | Unknown | Two decisions are settled, one remains open. Only the original counts are exact. |
| 5 | toy 5 A→T | 0 to 3 of 3 | Unknown | The position was never measured. |
| 6 | toy 2 A→C | 1 of 3 | 0 to 1/2 | The request repeats row 1. Count it once for a unique-candidate analysis. |

`pass_min` counts definite passes. `pass_max` adds every unresolved rule.
These conservative bounds allow for uncertainty shared across policies.
`exact_counts` counts policies with all four read counts, including real
zeros. The fraction is ALT count divided by callable read depth. If any
policy lacks exact counts or has no surviving reads, both fraction endpoints
are dots. Fractions use exact arithmetic. This measures sensitivity to the
chosen rules. It does not estimate the probability of a true variant.

## Change the calculation

To keep a toy report for your own tests, run the
[six-request example](../../research/second-look/REVISIT.md#try-six-requests-without-the-original-reads).
In the same shell, copy [analyze.py](analyze.py) and
[checked_revisit.py](checked_revisit.py) together.

```sh
builder=examples/second-look-builder
cp "$builder/analyze.py" "$builder/checked_revisit.py" "$work/"
```

Edit **`policy_sensitivity(answers)`** in `$work/analyze.py`.
It receives one answer per policy, baseline first, for a single requested ALT.
Return a dictionary with the same column names in the same order for every
request. The surrounding code retains the request ID, duplicate link,
measurement state and number of unresolved decisions.

For example, to identify candidates whose first revision **lost support**
relative to the baseline, replace the function with this one.

```python
def policy_sensitivity(answers):
    revision = answers[1]
    return {
        "revision": revision.policy,
        "transition": revision.transition,
        "lost": "." if revision.decision == "unresolved" else int(revision.transition == "lost"),
    }
```

Run your copy against the saved report with the synthetic archive's identity.

```sh
pin=$(python3 -c 'import json,sys; print(json.load(sys.stdin)["archive_sha256"])' < "$work/toy/manifest.json")
python3 "$work/analyze.py" "$work/first" --expect "$pin" \
  --candidates "$tool/requests.tsv" --policies "$tool/demo.tsv"
```

For the toy input, the `lost` column should read `1, 0, 0, 0, ., 1`.
The fifth request remains open. Keep the original [demo](demo.py) unchanged
as a control for the shipped calculation.

Each answer has `policy`, `decision`, `basis`, `depth`, `alt_count`, `forward`,
`reverse` and `transition`. For a bounded or absent observation all four counts
are Python `None`. A bounded decision can still be definitive. Use
`answer.depth is not None` when testing availability and `answer.depth > 0`
only after ruling out `None` when computing a fraction.

## Use a saved report

Use the original ordered candidates and policies, plus the trusted archive
SHA-256 recorded at capture. For stronger integrity checking, record the
SHA-256 of the completed report's `summary.json` independently when the review
is created, then supply it with `--summary-sha256`.

```sh
python3 examples/second-look-builder/analyze.py first-pass \
  --candidates changed.tsv --policies rules.tsv --expect "$ARCHIVE_SHA" \
  --summary-sha256 "$SUMMARY_SHA"
```

This reads only a single-sample `rosalind.second-look.revisit.v1` result and
its original query files. It accepts both complete and partial reports.
A missing `summary.json`, changed digest, omitted or reordered request,
invalid count, inconsistent duplicate, incorrect status or mismatched gap
inventory produces exit 2 and no result rows. Restore the original inputs
or rerun the review into a new directory. Exit 0 confirms a checked table,
including any unresolved requests it lists.

The reader checks reported identities and hashes, every ordered
request-policy pair, strand arithmetic, exact decisions, transitions, totals
and gap coordinates. It checks the digest of an emitted delta. It trusts the
summary unless pinned externally and cannot authenticate the sample, replay
an input delta, reconstruct unreported counts or independently establish a
bounded decision. Use the [source audit](../../research/second-look/REVISIT.md#audit-a-saved-result)
for that comparison. Keep inputs immutable and results local. Memory grows
with the request inventory. A temporary file holds the table until the final
checks pass.

Run the black-box conformance tests from the repository root.

```sh
python3 -m unittest discover -s examples/second-look-builder -p 'test_*.py'
```
