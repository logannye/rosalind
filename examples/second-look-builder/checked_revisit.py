"""Independent reader for saved Second Look revisit v1 reports. Standard library only."""

from __future__ import annotations

import hashlib
import json
import re
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction

CANDIDATES = "contig pos ref alt".split()
POLICIES = "name bq mapq min_depth min_alt min_strand min_fraction".split()
DECISIONS = (
    "request contig pos ref alt policy measurement decision basis depth "
    "alt_count forward reverse transition"
).split()


@dataclass(frozen=True)
class Answer:
    policy: str
    decision: str
    basis: str
    depth: int | None
    alt_count: int | None
    forward: int | None
    reverse: int | None
    transition: str


def check(valid, message):
    if not valid:
        raise ValueError(message)


def unique(pairs):
    obj = dict(pairs)
    check(len(obj) == len(pairs), "duplicate summary.json key")
    return obj


def uint(text):
    check(re.fullmatch(r"0|[1-9][0-9]{0,19}", text) and int(text) < 2**64, "invalid count")
    return int(text)


def checked(path, expected, limit):
    with path.open("rb") as source:
        raw = source.read(limit + 1)
    check(len(raw) <= limit, f"{path} exceeds {limit} bytes")
    if expected is not None:
        check(hashlib.sha256(raw).hexdigest() == expected, f"{path} SHA-256 mismatch")
    return raw


def inputs(path, expected, columns, limit):
    lines = checked(path, expected, limit).decode().splitlines()
    check(lines and lines[0].split("\t") == columns, f"{path}:1: wrong header")
    for number, line in enumerate(lines[1:], 2):
        values = line.split("\t")
        check(len(values) == len(columns), f"{path}:{number}: wrong column count")
        yield tuple(values)


def read_rules(path, digest):
    rules = {}
    for name, b, m, d, a, s, fraction in inputs(path, digest, POLICIES, 65536):
        check(
            name not in rules and re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]{0,47}", name),
            f"{path}: duplicate or invalid policy name",
        )
        b, m, d, a, s = map(uint, (b, m, d, a, s))
        if not rules:
            floors = b, m
        check(
            floors[0] <= b <= 93 and floors[1] <= m <= 254 and d and a,
            f"{path}: invalid threshold for {name}",
        )
        check(
            re.fullmatch(r"[01](?:\.[0-9]{1,20})?|[0-9]{1,20}/[1-9][0-9]{0,19}", fraction)
            and Fraction(fraction) <= 1,
            f"{path}: invalid fraction for {name}",
        )
        rules[name] = (b, m, d, a, s, Fraction(fraction))
    check(2 <= len(rules) <= 64, f"{path}: expected baseline and 1–63 revisions")
    return rules


def metadata(report, expect, pin):
    meta = json.loads(checked(report / "summary.json", pin, 1 << 20), object_pairs_hook=unique)
    check(meta["format"] == "rosalind.second-look.revisit.v1", "expected a revisit v1 report")
    check(
        re.fullmatch("[0-9a-f]{64}", expect) and meta["archive_sha256"] == expect,
        "archive SHA-256 mismatch",
    )
    check(
        isinstance(meta["sample"], str) and meta["sample"].strip() and meta["sample"].isprintable(),
        "invalid sample name",
    )
    check(type(meta["require_counts"]) is bool, "invalid require_counts")
    for field in ("requests", "gap_loci", "recounted_loci"):
        check(type(meta[field]) is int and 0 <= meta[field] <= 100000, f"invalid {field}")
    names = {"decisions.tsv", "gaps.bed"}
    required = {"archive.py", "bounds.py", "review.py", "revisit.py", "screening.py"}
    if meta["recounted_loci"]:
        check(meta["gap_loci"] == 0, "recounted report still has gaps")
        names.add("delta.json")
        required.update({"capture.py", "observations.py", "provenance.py", "remeasure.py"})
    outputs = meta["outputs_sha256"]
    check(
        isinstance(outputs, dict) and set(outputs) == names, "unexpected or missing output digest"
    )
    producer = meta["producer"]
    check(isinstance(producer, dict) and required <= producer.keys(), "missing revisit producer")
    hashes = [
        *producer.values(),
        *outputs.values(),
        meta["candidates_sha256"],
        meta["policies_sha256"],
    ]
    if meta["input_delta_sha256"] is not None:
        hashes.append(meta["input_delta_sha256"])
    check(all(re.fullmatch("[a-f0-9]{64}", h) for h in hashes), "invalid SHA-256")
    if "delta.json" in names:
        with (report / "delta.json").open("rb") as stream:
            digest = hashlib.sha256()
            for block in iter(lambda: stream.read(1 << 20), b""):
                digest.update(block)
            check(
                digest.hexdigest() == outputs["delta.json"],
                "delta.json SHA-256 mismatch",
            )
    return meta


def answer(name, rule, state, fields, original, same_floors):
    decision, basis, *values, transition = fields
    check(decision in ("pass", "fail", "unresolved"), "invalid decision")
    if state == "unmeasured":
        check(basis == "absent" and decision == "unresolved", "missing position reported as known")
    elif original is None or same_floors or state == "zero_depth":
        check(basis == "unchanged", "baseline or zero-depth counts must be unchanged")
    else:
        check(basis in ("unchanged", "empty", "joint", "bounds"), "invalid measured basis")

    if basis in ("absent", "bounds"):
        check(values == ["."] * 4, "absent and bounds rows require four dots")
        counts = (None,) * 4
    else:
        depth, alt, fwd, rev = counts = tuple(map(uint, values))
        check(fwd + rev == alt <= depth, "inconsistent depth, ALT or strand counts")
        if basis == "unchanged":
            check((depth == 0) == (state == "zero_depth"), "incorrect zero-depth state")
            if original is not None:
                check(counts == original, "unchanged counts differ from baseline")
        else:
            n, a, f, r = original
            check(
                depth < n and fwd <= f and rev <= r and depth - alt <= n - a,
                "stricter quality filters cannot add observations",
            )
            check(basis != "empty" or depth == 0, "empty counts must be zero")
        _, _, min_depth, min_alt, min_strand, fraction = rule
        passed = (
            depth >= min_depth
            and alt >= min_alt
            and min(fwd, rev) >= min_strand
            and Fraction(alt, depth) >= fraction
        )
        check(decision == ("pass" if passed else "fail"), "decision disagrees with counts")
    return Answer(name, decision, basis, *counts, transition)


def transition(baseline, decision):
    if decision == "unresolved":
        return "unresolved"
    if decision == baseline:
        return "stable_" + decision
    return "gained" if decision == "pass" else "lost"


def read_requests(report, candidates, policies, expect, summary_sha256=None):
    """Exhaust this iterator to verify the complete report, including late failures."""
    meta = metadata(report, expect, summary_sha256)
    rules = read_rules(policies, meta["policies_sha256"])
    base_floors = next(iter(rules.values()))[:2]
    seen, loci, gaps = {}, {}, set()
    totals = Counter()
    digest = hashlib.sha256()
    path = report / "decisions.tsv"
    count = line = 0
    with path.open("rb") as stream:

        def take():
            nonlocal line
            line += 1
            raw = stream.readline(9 << 20)
            digest.update(raw)
            check(raw.endswith(b"\n"), f"{path}:{line}: missing or incomplete row")
            return raw[:-1].decode().split("\t")

        check(take() == DECISIONS, f"{path}:1: wrong header")
        requests = inputs(candidates, meta["candidates_sha256"], CANDIDATES, 8 << 20)
        for count, req in enumerate(requests, 1):
            check(count <= meta["requests"], f"{candidates}: more requests than reported")
            contig, pos, ref, alt = req
            check(
                re.fullmatch(r"(?!#)[!-~]+", contig)
                and 1 <= uint(pos) <= 2**32
                and ref != alt
                and ref in tuple("ACGT")
                and alt in tuple("ACGT"),
                f"{candidates}:{count + 1}: invalid SNV",
            )
            key = contig, int(pos)
            group, original, measurement = [], None, None
            by_floor = {}
            for name, rule in rules.items():
                fields = take()
                try:
                    check(
                        len(fields) == len(DECISIONS) and fields[:6] == [str(count), *req, name],
                        "wrong request, allele, policy or order",
                    )
                    state = fields[6]
                    check(
                        state in ("measured", "unmeasured", "zero_depth")
                        and (measurement is None or measurement == state),
                        "inconsistent measurement",
                    )
                    measurement = state
                    a = answer(name, rule, state, fields[7:], original, rule[:2] == base_floors)
                    counts = (a.depth, a.alt_count, a.forward, a.reverse)
                    evidence = (a.basis, counts)
                    check(
                        by_floor.setdefault(rule[:2], evidence) == evidence,
                        "conflicting counts at identical quality floors",
                    )
                    if not group:
                        original = counts
                    baseline = group[0].decision if group else a.decision
                    check(
                        a.transition == transition(baseline, a.decision),
                        "incorrect transition from baseline",
                    )
                except ValueError as exc:
                    raise ValueError(f"{path}:{line}: {exc}") from exc
                totals[a.decision] += 1
                totals["exact_counts"] += a.depth is not None
                if a.decision == "unresolved" or (meta["require_counts"] and a.depth is None):
                    gaps.add(key)
                group.append(a)
            shared = hashlib.sha256(
                repr((ref, measurement, [(a.depth, a.basis) for a in group])).encode()
            ).digest()
            check(loci.setdefault(key, shared) == shared, f"{path}:{line}: conflicting locus")
            fingerprint = hashlib.sha256(repr(group).encode()).digest()
            first, prior = seen.setdefault(req, (count, fingerprint))
            check(prior == fingerprint, f"{path}:{line}: inconsistent duplicate")
            yield (
                {
                    "sample": meta["sample"],
                    "request": count,
                    **dict(zip(CANDIDATES, req)),
                    "duplicate_of": first if first != count else ".",
                    "measurement": measurement,
                },
                group,
            )
        check(not stream.read(1), f"{path}: unexpected extra decision")
    outputs = meta["outputs_sha256"]
    check(digest.hexdigest() == outputs[path.name], f"{path} SHA-256 mismatch")
    check(
        0 < count == meta["requests"] and meta["recounted_loci"] <= len(loci),
        "incorrect request or recount totals",
    )
    check(
        meta["totals"] == dict(totals) and all(type(v) is int for v in meta["totals"].values()),
        "incorrect decision totals",
    )
    check(
        meta["status"] == ("partial" if gaps else "complete") and meta["gap_loci"] == len(gaps),
        "incorrect status or gap count",
    )
    expected = "".join(f"{c}\t{p - 1}\t{p}\n" for c, p in sorted(gaps)).encode()
    check(
        checked(report / "gaps.bed", outputs["gaps.bed"], 16 << 20) == expected,
        "gaps.bed disagrees with unresolved requests",
    )
