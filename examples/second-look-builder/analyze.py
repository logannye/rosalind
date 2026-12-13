"""Summarize how much a candidate's support changes across screening policies."""

import argparse
import shutil
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

from checked_revisit import read_requests


def policy_sensitivity(answers):
    """Edit this calculation. Each answer represents one policy for one request."""
    passed = sum(a.decision == "pass" for a in answers)
    unresolved = sum(a.decision == "unresolved" for a in answers)
    fractions = [Fraction(a.alt_count, a.depth) for a in answers if a.depth]
    # A partial range could hide the policy with the weakest support.
    complete = len(fractions) == len(answers)
    return {
        "pass_min": passed,
        "pass_max": passed + unresolved,
        "fraction_min": min(fractions) if complete else ".",
        "fraction_max": max(fractions) if complete else ".",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("report", type=Path, help="directory written by revisit.py")
    p.add_argument("--candidates", type=Path, required=True, help="original ordered SNV TSV")
    p.add_argument("--policies", type=Path, required=True, help="original screening TSV")
    p.add_argument("--expect", required=True, help="trusted archive SHA-256")
    p.add_argument("--summary-sha256", help="optional independent pin for summary.json")
    args = p.parse_args()
    try:
        # Finish all input checks before sending any rows to the caller.
        with tempfile.TemporaryFile("w+", encoding="utf-8") as result:
            for request, answers in read_requests(**vars(args)):
                row = {
                    **request,
                    "policies": len(answers),
                    "unresolved": sum(a.decision == "unresolved" for a in answers),
                    "exact_counts": sum(a.depth is not None for a in answers),
                    **policy_sensitivity(answers),
                }
                if request["request"] == 1:
                    print(*row, sep="\t", file=result)
                print(*row.values(), sep="\t", file=result)
            result.seek(0)
            shutil.copyfileobj(result, sys.stdout)
    except (ValueError, OSError, TypeError, KeyError, RecursionError) as exc:
        p.error(f"{exc}. Restore the matching revisit report and original inputs.")


if __name__ == "__main__":
    main()
