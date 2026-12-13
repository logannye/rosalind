"""Check a saved review against fresh source observations. Experimental, local and read-only."""

import argparse
import json
import runpy
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import archive
import review
import revisit
import screening
from archive import check

ORACLE = review.HERE.parents[1] / "benchmarks/evidence/pysam_evidence.py"


@dataclass(frozen=True)
class Answer:
    key: tuple
    measured: bool
    decision: str
    counts: tuple | None


def compare(pairs):
    """Conservative answers may omit counts. A definitive claim always has to agree."""
    totals = Counter()
    for i, (saved, fresh) in enumerate(pairs, 1):
        where = f"row {i}, {saved.key}"
        check(
            saved.key == fresh.key and saved.measured == fresh.measured,
            f"{where}: different request, order or observation coverage",
        )
        if not fresh.measured:
            check(
                saved.decision == "unresolved" and saved.counts is None,
                f"{where}: missing observation reported as measured",
            )
            totals["unmeasured"] += 1
        elif saved.decision == "unresolved":
            check(saved.counts is None, f"{where}: unexpected exact counts on an open screen")
            totals["uncertain"] += 1
        else:
            check(
                saved.decision in ("pass", "fail") and saved.decision == fresh.decision,
                f"{where}: decision differs from fresh computation",
            )
            totals["definitive"] += 1
            if saved.counts is not None:
                check(
                    saved.counts == fresh.counts,
                    f"{where}: exact counts differ from fresh computation",
                )
                totals["exact_counts"] += 1
        totals["rows"] += 1
    check(totals["rows"], "empty result inventory")
    return dict(totals)


def load(path, limit=1 << 20):
    raw, digest = revisit.read_bytes(path, limit)
    return json.loads(raw, object_pairs_hook=archive.unique), digest


def sky(args):
    import astronomy

    meta = astronomy.open_archive(args.archive, args.expect)
    rules, policy_hash = astronomy.policies(args.policies)
    raw = astronomy.inputs(args.raw)
    check(
        meta["source_sha256"] == raw[3], "raw survey differs from the archive, restore the snapshot"
    )
    report, sha = load(args.report, 128 << 20)
    rows = astronomy.review(meta, rules)
    expected = dict(
        format="rosalind.sky.review.v1",
        archive_sha256=args.expect,
        policies_sha256=policy_hash,
        status="partial" if any(r["decision"] == "unmeasured" for r in rows) else "complete",
        rows=rows,
    )
    check(
        archive.identity(expected) == archive.identity(report),
        f"{args.report}: mixed version, incomplete or inconsistent review. Rerun astronomy.py compare",
    )

    def answer(row):
        missing = row["decision"] == "unmeasured"
        return Answer(
            (row["target"], row["policy"]),
            not missing,
            "unresolved" if missing else row["decision"],
            None if missing else (row["observed_nights"], row["qualifying_nights"]),
        )

    stats = compare(
        (answer(a), answer(b)) for a, b in zip(rows, astronomy.sql_rows(raw, rules), strict=True)
    )
    return dict(
        unit="distinct observed target-night, noon UTC",
        changes="score floor and minimum nights",
        archive_format=meta["format"],
        profile=meta["profile"],
        raw_sha256=raw[3],
        policies_sha256=policy_hash,
        report_sha256=sha,
        oracle="SQLite raw distinct dates",
        result=stats,
        producer=review.code_identity(review.HERE / "astronomy.py", review.HERE / "archive.py"),
    )


def direct(opened, req, rules, oracle, new):
    """Direct CIGAR traversal and integer thresholds independent of the retained margins."""
    bam, groups, selected = opened
    counts = [[0, 0, 0] for _ in rules]
    pos = req.pos - 1
    check(req.pos <= bam.get_reference_length(req.contig), f"{req.key}: outside BAM reference")
    for read in bam.fetch(req.contig, pos, req.pos):
        if read.is_unmapped:
            continue
        check(
            read.has_tag("RG") and read.get_tag("RG") in groups,
            f"{req.key}: unknown sample assignment",
        )
        if groups[read.get_tag("RG")] != selected:
            continue
        check(not any(op == 6 for op, _ in read.cigartuples or ()), f"{req.key}: padded CIGAR")
        offset = oracle["query_position"](read, pos)
        if (
            new
            and offset is not None
            and not oracle["first_failure"](read, offset, rules[0].mapq, rules[0].bq)
        ):
            check(
                read.query_qualities is not None,
                f"{req.key}: unavailable quality array, use native extraction",
            )
        if offset is None or read.query_qualities is None:
            continue
        base = read.query_sequence[offset].upper()
        if base == "=":
            base = req.ref
        if base not in "ACGT":
            continue
        bq = read.query_qualities[offset]
        if bq == 255:
            continue
        for policy, slots in zip(rules, counts, strict=True):
            if bq < policy.bq or oracle["first_failure"](read, offset, policy.mapq, policy.bq):
                continue
            check(bq <= 93, f"{req.key}: invalid quality")
            slots[0] += 1
            if base == req.alt:
                slots[1 + int(read.is_reverse)] += 1
    for policy, (depth, f, r) in zip(rules, counts, strict=True):
        screen = policy.screen
        ok = (
            depth >= screen.depth
            and f + r >= screen.alt
            and min(f, r) >= screen.strand
            and Fraction(f + r, depth) >= screen.fraction
        )
        yield "pass" if ok else "fail", (depth, f + r, f, r)


def pairs(path, requests, rules, rows, opened, totals, seen):
    oracle = runpy.run_path(str(ORACLE))
    with path.open(encoding="utf-8", newline="") as table:
        check(table.readline() == "\t".join(revisit.COLUMNS) + "\n", f"{path}:1: wrong schema")
        for i, req in enumerate(requests, 1):
            row = rows.get(req.key)
            actual = revisit.decisions(req, row, rules)
            reference = (
                direct(opened, req, rules, oracle, req.key not in seen)
                if row
                else [("unresolved", None)] * len(rules)
            )
            for j, (result, (fresh, observation)) in enumerate(zip(actual, reference, strict=True)):
                key = (i, *req.fields(), result[0])
                line = "\t".join(map(str, (i, *req.fields(), *result))) + "\n"
                check(
                    table.readline() == line,
                    f"{path}:{(i - 1) * len(rules) + j + 2}: differs from archive replay",
                )
                if j == 0 and row:
                    check(
                        (result[1] == "zero_depth") == (observation[0] == 0),
                        f"{key}: wrong zero state",
                    )
                known = None if result[4] == "." else result[4:8]
                totals[result[2]] += 1
                totals["exact_counts"] += known is not None
                yield (
                    Answer(key, row is not None, result[2], known),
                    Answer(key, row is not None, fresh, observation),
                )
        check(not table.read(1), f"{path}: extra decisions beyond request inventory")


def snv(args):
    from observations import loci
    from remeasure import open_bam

    check(args.bam and args.receipt, "supply the original --bam and --receipt for a fresh check")
    meta = archive.manifest(args.archive, args.expect)
    source = revisit.source_for(meta, args.receipt, args.descriptor)
    requests, query_hash = revisit.candidates(args.candidates)
    rules, policy_hash = screening.policies(args.policies, meta["bq"], meta["mapq"])
    path = args.report / "summary.json"
    summary, sha = load(path)
    check(
        summary["format"] == revisit.FORMAT
        and summary["archive_sha256"] == args.expect
        and summary["sample"] == meta["sample"]
        and summary["candidates_sha256"] == query_hash
        and summary["policies_sha256"] == policy_hash
        and type(summary["require_counts"]) is bool
        and summary["requests"] == len(requests),
        f"{path}: mismatched version, sample, archive or request. Use original inputs",
    )
    outputs = summary["outputs_sha256"]
    previous = revisit.read_delta(args.delta, summary["input_delta_sha256"], meta)
    original = revisit.inventory(args.archive, meta, requests, previous)
    required = revisit.gaps(requests, original, rules, summary["require_counts"])
    rows = original
    delta = previous
    if "delta.json" in outputs:
        delta = revisit.read_delta(args.report / "delta.json", outputs["delta.json"], meta)
        check(
            required
            and set(delta) == set(previous) | set(required)
            and all(delta[k] == r for k, r in previous.items()),
            "extension must retain earlier rows and fill only requested gaps",
        )
        rows = revisit.inventory(args.archive, meta, requests, delta)
    check(summary["recounted_loci"] == len(delta) - len(previous), "incorrect gap accounting")
    wanted = {r.key for r in requests}
    seen = set()
    for raw in loci(args.evidence, source, all_alts=True):
        key = raw.contig, raw.pos
        if key in wanted:
            check(
                key in rows and rows[key].ref == raw.ref,
                f"{key}: missing or inconsistent original evidence",
            )
            seen.add(key)
    check(set(rows) == seen | (wanted & delta.keys()), "unsupported measurement outside inventory")
    outside = [r for r in requests if r.key in rows and r.key not in seen]
    if outside:
        revisit.verify_refs(args.reference, source, outside)
    needed = revisit.gaps(requests, rows, rules, summary["require_counts"])
    bed = "".join(f"{c}\t{p - 1}\t{p}\n" for c, p in sorted(needed))
    check(
        (args.report / "gaps.bed").read_bytes() == bed.encode()
        and summary["gap_loci"] == len(needed)
        and summary["status"] == ("partial" if needed else "complete"),
        f"{path}: inconsistent status or gaps",
    )
    totals = Counter()
    with open_bam(args.bam, source) as opened:
        stats = compare(
            pairs(args.report / "decisions.tsv", requests, rules, rows, opened, totals, seen)
        )
    check(dict(totals) == summary["totals"], f"{path}: incorrect decision totals")
    check(
        archive.digest(path) == sha
        and set(outputs)
        in ({"decisions.tsv", "gaps.bed"}, {"decisions.tsv", "gaps.bed", "delta.json"})
        and all(archive.digest(args.report / k) == v for k, v in outputs.items()),
        f"{path}: changed or incomplete report",
    )
    code = revisit.producer("capture")
    code.update(
        review.code_identity(
            ORACLE,
            *(screening.SIBLING / f"{n}.py" for n in ("provenance", "observations", "remeasure")),
        )
    )
    return dict(
        unit="one callable read at one named-sample SNV",
        changes="candidate list, raised quality floors, depth, support, strand and fraction",
        archive_format=meta["format"],
        raw=meta["source"],
        profile=dict(sample=meta["sample"], bq=meta["bq"], mapq=meta["mapq"]),
        policies_sha256=policy_hash,
        candidates_sha256=query_hash,
        report_sha256=sha,
        oracle="direct BAM CIGAR traversal, REF from bound TSV or FASTA",
        result=stats,
        producer=code,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    choices = parser.add_subparsers(dest="domain", required=True)
    dna = choices.add_parser(
        "snv", help="check a revisit result against the original BAM", allow_abbrev=False
    )
    stars = choices.add_parser(
        "sky", help="check an astronomy review against raw survey tables", allow_abbrev=False
    )
    for cmd in (dna, stars):
        cmd.add_argument("archive", type=Path)
        cmd.add_argument("--expect", required=True, help="trusted capture SHA-256")
        cmd.add_argument("--policies", required=True, type=Path)
        cmd.add_argument(
            "--report", required=True, type=Path, help="revisit directory or sky review JSON"
        )
        cmd.add_argument("--out", required=True, type=Path, help="new verification directory")
    stars.add_argument("--raw", type=Path, required=True, help="original survey directory")
    dna.add_argument("--candidates", type=Path, required=True)
    dna.add_argument("--evidence", type=Path, required=True, help="original evidence TSV")
    dna.add_argument("--delta", type=Path, help="delta used as input by revisit")
    revisit.sources(dna)
    args = parser.parse_args()
    try:
        with review.stage(args.out, "audit.json") as dest:
            body = snv(args) if args.domain == "snv" else sky(args)
            body["producer"]["audit.py"] = archive.digest(Path(__file__))
            review.write_json(
                dest / "audit.json",
                dict(
                    format="rosalind.replay-audit.preview.v1",
                    domain=args.domain,
                    archive_sha256=args.expect,
                    **body,
                ),
            )
        print(
            f"Matched fresh observations within declared coverage. {body['result']}. See {args.out / 'audit.json'}"
        )
    except revisit.ERRORS as exc:
        parser.error(f"Audit failed. Restore the matching inputs and complete report. {exc}")


if __name__ == "__main__":
    main()
