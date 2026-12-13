"""Evaluate at-least-K sample screens over a pinned roster, including missing members."""

import argparse
import re
from dataclasses import dataclass
from pathlib import Path

import archive
import review
import revisit
import screening
from archive import check

ROSTER = "sample archive archive_sha256 delta delta_sha256".split()
AGGREGATE = (
    "request contig pos ref alt policy denominator minimum lower upper decision "
    "missing unmeasured uncertain skipped"
).split()


@dataclass(frozen=True)
class Member:
    sample: str
    root: Path | None
    key: str
    delta: Path | None
    digest: str | None


def roster(path, expected):
    data, digest = revisit.read_bytes(path, 1 << 20)
    check(expected == digest, f"{path}: roster mismatch, restore the complete frozen list")
    lines = data.decode().splitlines()
    check(
        lines and lines[0].split("\t") == ROSTER, f"{path}:1: use tab-separated {' '.join(ROSTER)}"
    )
    members = {}
    for i, text in enumerate(lines[1:], 2):
        where = f"{path}:{i}"
        fields = text.split("\t")
        check(len(fields) == 5, f"{where}: expected five fields. Mark missing files with dots")
        sample, root, key, delta, pin = fields
        check(
            sample.isprintable()
            and sample.strip() == sample
            and sample not in ("", ".")
            and sample not in members,
            f"{where}: use a unique, nonempty sample ID",
        )
        for name, sha in ((root, key), (delta, pin)):
            check(
                (name == "." and sha == ".")
                or (name and name != "." and re.fullmatch("[0-9a-f]{64}", sha)),
                f"{where}: pair each file with its SHA-256",
            )
        check(root != "." or delta == ".", f"{where}: extension without a primary archive")
        members[sample] = Member(
            sample,
            path.parent / root if root != "." else None,
            key,
            path.parent / delta if delta != "." else None,
            pin if pin != "." else None,
        )
    check(
        any(m.root for m in members.values()),
        f"{path}: need a measured member to establish the profile",
    )
    return list(members.values())


def verify_member(member, expected):
    meta = archive.manifest(member.root, member.key)
    check(
        meta["format"] == archive.FORMAT and meta["sample"] == member.sample,
        f"{member.sample}: wrong named sample or synthetic archive, check the roster",
    )
    ref = meta["source"].get("reference_blake3", "")
    check(
        isinstance(ref, str) and re.fullmatch("[0-9a-f]{64}", ref),
        f"{member.sample}: reference identity required. Repack from a reference-bound receipt",
    )
    profile = ref, meta["bq"], meta["mapq"]
    check(
        expected is None or profile == expected,
        f"{member.sample}: reference or quality floors differ, harmonize before review",
    )
    return meta, profile


@dataclass
class Interval:
    n: int
    k: int
    passed: int = 0
    failed: int = 0
    missing: int = 0
    unmeasured: int = 0
    uncertain: int = 0
    skipped: int = 0

    @property
    def decision(self):
        if self.passed >= self.k:
            return "pass"
        if self.n - self.failed < self.k:
            return "fail"
        return "unresolved"

    def add(self, measurement, decision):
        if decision == "pass":
            self.passed += 1
        elif decision == "fail":
            self.failed += 1
        elif measurement == "missing":
            self.missing += 1
        elif measurement == "unmeasured":
            self.unmeasured += 1
        else:
            self.uncertain += 1

    def fields(self):
        errors = self.missing, self.unmeasured, self.uncertain, self.skipped
        check(self.passed + self.failed + sum(errors) == self.n, "incomplete specimen accounting")
        return self.n, self.k, self.passed, self.n - self.failed, self.decision, *errors


def evaluate(members, requests, rules, profile, states, table, early):
    if not early:
        revisit.line(table, ["sample", *revisit.COLUMNS])
    for member in members:
        rows = {}
        if member.root:
            meta, _ = verify_member(member, profile)
            delta = revisit.read_delta(member.delta, member.digest, meta)
            rows = revisit.inventory(member.root, meta, requests, delta)
        for i, req in enumerate(requests):
            group = states[i]
            row = rows.get(req.key)
            if not early and member.root:
                results = revisit.decisions(req, row, rules)
            for j, rule in enumerate(rules):
                state = group[j]
                if not member.root:
                    result = (
                        rule.name,
                        "missing",
                        "unresolved",
                        "absent",
                        *["."] * 4,
                        "unresolved",
                    )
                elif early:
                    if row is not None and state.decision != "unresolved":
                        state.skipped += 1
                        continue
                    result = next(revisit.decisions(req, row, [rule]))
                else:
                    result = next(results)
                state.add(result[1], result[2])
                if not early:
                    revisit.line(table, [member.sample, i + 1, *req.fields(), *result])


def run(args):
    members = roster(args.roster, args.expect)
    check(
        1 <= args.at_least <= len(members),
        f"--at-least must be between 1 and the full denominator {len(members)}",
    )
    _, profile = verify_member(next(m for m in members if m.root), None)
    requests, query_hash = revisit.candidates(args.candidates)
    rules, rule_hash = screening.policies(args.policies, *profile[1:])
    check(len(requests) * len(rules) <= 500000, "split the request into <= 500,000 policy rows")
    states = [[Interval(len(members), args.at_least) for _ in rules] for _ in requests]
    early = args.aggregate_only
    with review.stage(args.out, "summary.json") as dest:
        if early:
            evaluate(members, requests, rules, profile, states, None, True)
        else:
            with (dest / "members.tsv").open("x", encoding="utf-8", newline="") as table:
                evaluate(members, requests, rules, profile, states, table, False)
        unknown = skipped = unresolved = 0
        with (dest / "aggregate.tsv").open("x", encoding="utf-8", newline="") as table:
            revisit.line(table, AGGREGATE)
            for i, req in enumerate(requests):
                for rule, state in zip(rules, states[i], strict=True):
                    unknown += state.missing + state.unmeasured + state.uncertain
                    skipped += state.skipped
                    unresolved += state.decision == "unresolved"
                    revisit.line(table, (i + 1, *req.fields(), rule.name, *state.fields()))
        missing = [m.sample for m in members if not m.root]
        partial = unresolved if early else unknown
        summary = dict(
            format="rosalind.second-look.cohort.v1",
            roster_sha256=args.expect,
            policies_sha256=rule_hash,
            candidates_sha256=query_hash,
            reference_blake3=profile[0],
            bq=profile[1],
            mapq=profile[2],
            denominator=len(members),
            minimum=args.at_least,
            missing_samples=missing,
            aggregate_only=early,
            skipped_member_decisions=skipped,
            unresolved_member_decisions=unknown,
            unresolved_aggregates=unresolved,
            status="partial" if partial else "complete",
            producer=revisit.producer("cohort"),
            outputs_sha256={p.name: archive.digest(p) for p in dest.iterdir()},
        )
        review.write_json(dest / "summary.json", summary)
    print(
        f"{summary['status'].upper()} · {len(members)} members · {len(missing)} missing · "
        f"{unresolved} unresolved aggregates. See {args.out / 'aggregate.tsv'}"
    )
    if early:
        print(f"Aggregate only. Skipped {skipped} decisions. No specimen list produced.")
    if args.require_complete and partial:
        raise SystemExit(3)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("roster", type=Path, help="frozen specimen table, dots for missing sources")
    parser.add_argument("--expect", required=True, help="trusted SHA-256 of the entire roster TSV")
    parser.add_argument("--at-least", type=int, required=True, help="minimum passing specimens")
    parser.add_argument(
        "--aggregate-only",
        action="store_true",
        help="stop counting determined results, omit per-specimen output",
    )
    revisit.inputs(parser)
    args = parser.parse_args()
    try:
        run(args)
    except revisit.ERRORS as exc:
        parser.error(f"Cannot review cohort. Check the named input. {exc}")


if __name__ == "__main__":
    main()
