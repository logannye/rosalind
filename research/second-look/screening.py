"""Exact thresholds and conservative fallbacks for offline review of measured positions."""

import hashlib
import re
import sys
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

from archive import BASES, MAX_COUNT, check

SIBLING = Path(__file__).resolve().parents[1] / "filter-sensitivity"
sys.path.insert(0, str(SIBLING))
from bounds import Screen, evaluate  # noqa: E402

HEADER = "name bq mapq min_depth min_alt min_strand min_fraction".split()
COLUMNS = (
    "contig pos ref alt policy decision basis depth alt_count forward reverse transition".split()
)
METRICS = "pass fail unresolved gained lost stable_pass stable_fail exact".split()


@dataclass(frozen=True)
class Policy:
    name: str
    bq: int
    mapq: int
    screen: Screen

    def summary(self, counts):
        return dict(
            name=self.name,
            bq=self.bq,
            mapq=self.mapq,
            min_depth=self.screen.depth,
            min_alt=self.screen.alt,
            min_strand=self.screen.strand,
            min_fraction=str(self.screen.fraction),
            **{k: counts[k] for k in METRICS},
        )


def integer(text):
    check(
        re.fullmatch(r"0|[1-9][0-9]{0,19}", text) and int(text) <= MAX_COUNT,
        f"expected a nonnegative integer through {MAX_COUNT}, got {text[:32]!r}",
    )
    return int(text)


def policy_data(path):
    with path.open("rb") as src:
        data = src.read(65537)
    check(len(data) <= 65536, f"{path}: use a policy TSV of at most 64 KiB")
    return data


def policies(path, bq, mapq):
    data = policy_data(path)
    return parse_policies(data.decode(), path, bq, mapq), hashlib.sha256(data).hexdigest()


def parse_policies(text, path, bq, mapq):
    rows = text.splitlines()
    check(
        rows and rows[0].split("\t") == HEADER,
        f"{path}:1: expected columns {' '.join(HEADER)} separated by tabs",
    )
    check(3 <= len(rows) <= 65, f"{path}: supply one baseline and 1 to 63 comparisons")
    rules = []
    for line, row in enumerate(rows[1:], 2):
        try:
            name, base, mapping, depth, alt, strand, fraction = row.split("\t")
            check(
                re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]{0,47}", name)
                and name not in {p.name for p in rules},
                "use a unique short policy name starting with a letter",
            )
            base, mapping = integer(base), integer(mapping)
            check(
                bq <= base <= 93 and mapq <= mapping <= 254,
                f"require BQ {bq}..93 and MAPQ {mapq}..254, re-extract for lower floors",
            )
            check(
                rules or (base, mapping) == (bq, mapq),
                f"first policy must use original floors BQ {bq} and MAPQ {mapq}",
            )
            check(
                re.fullmatch(r"[01](?:\.[0-9]{1,20})?|[0-9]{1,20}/[1-9][0-9]{0,19}", fraction),
                "use a decimal or fraction such as 0.02 or 1/50",
            )
            screen = Screen(integer(depth), integer(alt), integer(strand), Fraction(fraction))
            rules.append(Policy(name, base, mapping, screen))
        except ValueError as exc:
            raise ValueError(f"{path}:{line}: {exc}") from exc
    return rules


def retained(histogram, floor):
    return sum(count for q, count in histogram.items() if q >= floor)


def measure(row, policy):
    """Never infer exact strand counts from independent quality margins."""
    n = row.depth
    b = retained(row.bq, policy.bq)
    m = retained(row.mapq, policy.mapq)
    if b == m == n:
        return "unchanged", row.counts, b, m
    if not min(b, m):
        return "empty", [0] * 8, b, m
    if row.cells is None:
        return "bounds", None, b, m
    counts = [0] * 8
    for base, rev, bq, mq, count in row.cells:
        if bq >= policy.bq and mq >= policy.mapq:
            counts[2 * BASES.index(base) + rev] += count
    return "joint", counts, b, m


def decide(row, alt, policy, measurement):
    basis, counts, b, m = measurement
    i = 2 * BASES.index(alt)
    if counts is not None:
        f, r = counts[i : i + 2]
        depth = sum(counts)
        return policy.screen.classify(depth, f, r), basis, (depth, f + r, f, r)
    result = evaluate(row.depth, *row.counts[i : i + 2], b, m, policy.screen)
    return result.decision, basis, (".",) * 4


def from_locus(raw):
    from archive import Site

    return Site(
        raw.contig,
        raw.pos,
        raw.ref,
        [n for b in BASES for n in raw.strands[b]],
        raw.bq,
        raw.mapq,
        None,
    )


def uncertainty(site, rules):
    """Count unresolved ALTs using only the original margins, even on archive readback."""
    from dataclasses import replace

    site = replace(site, cells=None)
    result = {}
    for policy in rules:
        measurement = measure(site, policy)
        if measurement[1] is None:
            n = sum(decide(site, a, policy, measurement)[0] == "unresolved" for a in site.alts)
            if n:
                result[policy.name] = n
    return result


def transition(baseline, decision):
    if decision == "unresolved":
        return decision
    if baseline == decision:
        return "stable_" + decision
    return "gained" if decision == "pass" else "lost"


def compare(rows, rules, table, bed, focus=False):
    table.write("\t".join(COLUMNS) + "\n")
    totals = [Counter() for _ in rules]
    examples = []
    zero = needed = omitted = 0
    for row in rows:
        zero += row.depth == 0
        unresolved = False
        measurements = [measure(row, p) for p in rules]
        for alt in row.alts:
            group = []
            relevant = False
            for j, p in enumerate(rules):
                decision, basis, numbers = decide(row, alt, p, measurements[j])
                if j == 0:
                    baseline = decision
                delta = transition(baseline, decision)
                totals[j][decision] += 1
                totals[j]["exact"] += basis != "bounds"
                if decision == "unresolved":
                    unresolved = True
                else:
                    totals[j][delta] += 1
                fields = list(
                    map(
                        str,
                        (
                            row.contig,
                            row.pos,
                            row.ref,
                            alt,
                            p.name,
                            decision,
                            basis,
                            *numbers,
                            delta,
                        ),
                    )
                )
                relevant |= decision != "fail"
                group.append("\t".join(fields) + "\n")
                if delta in ("gained", "lost", "unresolved") and len(examples) < 30:
                    examples.append(dict(zip(COLUMNS, fields, strict=True)))
            if focus and not relevant:
                omitted += 1
            else:
                table.writelines(group)
        if unresolved:
            bed.write(f"{row.contig}\t{row.pos - 1}\t{row.pos}\n")
            needed += 1
    return {
        "policies": [p.summary(counts) for p, counts in zip(rules, totals, strict=True)],
        "zero_depth_loci": zero,
        "omitted_all_fail_alts": omitted,
        "focused": focus,
        "remeasure_loci": needed,
    }, examples
