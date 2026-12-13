"""Count qualifying observing nights from one synthetic survey snapshot."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sqlite3
from contextlib import closing
from datetime import date, datetime, timedelta
from pathlib import Path

from archive import check, identity, unique


FORMAT = "rosalind.sky.archive.v1"
FLOOR = 500
PROFILE = {
    "camera": "DEMO",
    "band": "r",
    "start_utc": "12:00:00",
    "quality": "clean",
    "min_score_milli": FLOOR,
}
ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")
FILES = ("targets.tsv", "visits.tsv", "detections.tsv")


def read(path, limit=1 << 20):
    with path.open("rb") as stream:
        raw = stream.read(limit + 1)
    check(len(raw) <= limit, f"{path}: exceeds {limit} bytes, supply a smaller snapshot")
    return raw


def table(path, header, parse):
    raw = read(path)
    text = raw.decode("ascii").replace("\r\n", "\n")
    check(not re.search(r"[^\t\n -~]", text), f"{path}: use ASCII TSV with LF or CRLF endings")
    lines = text.removesuffix("\n").split("\n")
    columns = header.split()
    check(lines[0].split("\t") == columns, f"{path}:1: expected TSV columns {header}")
    records = {}
    for line, text in enumerate(lines[1:], 2):
        try:
            key, *rest = text.split("\t")
            check(len(rest) + 1 == len(columns), f"expected TSV columns {header}")
            check(ID.fullmatch(key), "use a 1–64 character ASCII identifier")
            check(key not in records, f"duplicate ID {key!r}, reconcile the input snapshot")
            records[key] = parse(*rest)
        except ValueError as exc:
            raise ValueError(f"{path}:{line}: {exc}") from exc
    return records, hashlib.sha256(raw).hexdigest()


def number(text, low, high, unit):
    check(
        re.fullmatch(r"0|[1-9][0-9]{0,5}", text) and low <= int(text) <= high,
        f"expected an integer {unit} from {low} to {high}",
    )
    return int(text)


def policies(path):
    def rule(score, nights):
        cutoff = number(score, FLOOR, 1000, "score in thousandths")
        return cutoff, number(nights, 1, 99999, "night count")

    rules, digest = table(path, "name min_score_milli min_nights", rule)
    check(1 <= len(rules) <= 64, f"{path}: provide 1 to 64 policies")
    return rules, digest


def inputs(directory):
    def visit(target, utc, camera, band):
        check(target in targets, "unknown target, check targets.tsv")
        check((camera, band) == ("DEMO", "r"), "only DEMO camera and r band are supported")
        check(
            re.fullmatch(r"20[0-9]{2}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}Z", utc),
            "use UTC YYYY-MM-DDTHH:MM:SSZ in 2000–2099",
        )
        datetime.strptime(utc, "%Y-%m-%dT%H:%M:%SZ")
        return target, utc

    def detection(visit_id, score, quality):
        check(visit_id in visits, "unknown visit, check visits.tsv")
        check(quality in ("clean", "saturated", "masked"), "expected clean, saturated or masked")
        return visit_id, number(score, 0, 1000, "score in thousandths"), quality

    source = {}
    targets, source[FILES[0]] = table(directory / FILES[0], "target", lambda: None)
    check(1 <= len(targets) <= 5000, "targets.tsv: provide 1 to 5000 targets")
    visits, source[FILES[1]] = table(directory / FILES[1], "visit target utc camera band", visit)
    detections, source[FILES[2]] = table(
        directory / FILES[2], "detection visit score_milli quality", detection
    )
    return sorted(targets), visits, detections, source


def night(utc):
    return (datetime.fromisoformat(utc) - timedelta(hours=12)).date().isoformat()


def capture(raw):
    targets, visits, detections, source = raw
    maxima = {target: {} for target in targets}
    for target, utc in visits.values():
        maxima[target][night(utc)] = None
    for key, score, quality in detections.values():
        if quality == "clean" and score >= FLOOR:
            target, utc = visits[key]
            days = maxima[target]
            day = night(utc)
            days[day] = max(score, days[day] or 0)
    body = dict(format=FORMAT, profile=PROFILE, source_sha256=source, targets=maxima)
    return dict(body, archive_sha256=identity(body))


def open_archive(path, expected):
    data = json.loads(read(path, 16 << 20), object_pairs_hook=unique)
    check(type(data) is dict, "expected a sky archive object")
    key = data.pop("archive_sha256")
    check(identity(data) == key, "archive digest mismatch, restore the capture")
    check(expected is None or expected == key, "wrong snapshot, check --expect")
    check(
        set(data) == {"format", "profile", "source_sha256", "targets"}
        and data["format"] == FORMAT
        and identity(data["profile"]) == identity(PROFILE),
        "unsupported archive or quality profile, use the matching reader",
    )
    source = data["source_sha256"]
    check(
        type(source) is dict
        and set(source) == set(FILES)
        and all(re.fullmatch("[a-f0-9]{64}", h) for h in source.values()),
        "expected all three input digests",
    )
    targets = data["targets"]
    check(type(targets) is dict and 1 <= len(targets) <= 5000, "invalid target inventory")
    for target, nights in targets.items():
        check(ID.fullmatch(target) and type(nights) is dict, "invalid target or nightly table")
        for day, score in nights.items():
            check(
                date.fromisoformat(day).isoformat() == day and "1999-12-31" <= day <= "2099-12-31",
                f"{target}: invalid observing date {day!r}",
            )
            check(
                score is None or (type(score) is int and FLOOR <= score <= 1000),
                f"{target} {day}: invalid nightly score",
            )
    return dict(data, archive_sha256=key)


def result(target, policy, observed, count, minimum):
    decision = "pass" if count >= minimum else "fail"
    return dict(
        target=target,
        policy=policy,
        observed_nights=observed,
        qualifying_nights=count if observed else None,
        decision=decision if observed else "unmeasured",
    )


def review(saved, rules):
    rows = []
    for target, nights in sorted(saved["targets"].items()):
        for name, (cut, minimum) in rules.items():
            count = sum(score is not None and score >= cut for score in nights.values())
            rows.append(result(target, name, len(nights), count, minimum))
    return rows


def simple_table(raw, rules):
    """Keep one row per clean detection and the separate visit inventory in memory."""
    targets, visits, detections, _ = raw
    observed = {t: set() for t in targets}
    saved = {t: [] for t in targets}
    for target, utc in visits.values():
        observed[target].add(night(utc))
    for visit, score, quality in detections.values():
        if quality == "clean":
            target, utc = visits[visit]
            saved[target].append((night(utc), score))
    rows = []
    for target in targets:
        for name, (cut, minimum) in rules.items():
            passing = {day for day, score in saved[target] if score >= cut}
            rows.append(result(target, name, len(observed[target]), len(passing), minimum))
    return rows


def sql_rows(raw, rules):
    """Fresh SQLite reference. Compute dates, vetoes, distinct nights and decisions in SQL."""
    targets, visits, detections, _ = raw
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("""
            CREATE TABLE targets(target TEXT PRIMARY KEY);
            CREATE TABLE visits(id TEXT PRIMARY KEY, target TEXT, utc TEXT);
            CREATE TABLE detections(visit TEXT, score INTEGER, quality TEXT);
            CREATE TABLE policies(seq INTEGER, policy TEXT, cut INTEGER, required INTEGER);
        """)
        db.executemany("INSERT INTO targets VALUES (?)", [(t,) for t in targets])
        db.executemany("INSERT INTO visits VALUES (?,?,?)", [(v, *r) for v, r in visits.items()])
        db.executemany("INSERT INTO detections VALUES (?,?,?)", detections.values())
        db.executemany(
            "INSERT INTO policies VALUES (?,?,?,?)",
            [(i, name, *r) for i, (name, r) in enumerate(rules.items())],
        )
        db.row_factory = sqlite3.Row
        query = """
            WITH counts AS (
                SELECT t.target, p.seq, p.policy, p.required,
                       COUNT(DISTINCT date(v.utc, '-12 hours')) AS observed_nights,
                       COUNT(DISTINCT CASE WHEN d.quality = 'clean' AND d.score >= p.cut
                             THEN date(v.utc, '-12 hours') END) AS n
                FROM targets t CROSS JOIN policies p
                LEFT JOIN visits v ON v.target = t.target
                LEFT JOIN detections d ON d.visit = v.id
                GROUP BY t.target, p.seq, p.policy, p.required
            )
            SELECT target, policy, observed_nights,
                   CASE WHEN observed_nights > 0 THEN n END AS qualifying_nights,
                   CASE WHEN observed_nights = 0 THEN 'unmeasured'
                        WHEN n >= required THEN 'pass' ELSE 'fail' END AS decision
            FROM counts ORDER BY target, seq
        """
        return [dict(row) for row in db.execute(query)]


def fresh(directory_path: Path, policies_path: Path) -> list[dict]:
    """Rebuild from raw inputs only. No retained summaries are used."""
    return sql_rows(inputs(directory_path), policies(policies_path)[0])


def execute(args):
    if args.action == "pack":
        saved = capture(inputs(args.directory))
        encoded = (json.dumps(saved, sort_keys=True, indent=2) + "\n").encode()
        check(len(encoded) <= 16 << 20, "archive exceeds 16 MiB, use a smaller survey")
        with args.out.open("xb") as out:
            out.write(encoded)
        return {"archive_sha256": saved["archive_sha256"], "targets": len(saved["targets"])}

    rules, digest = policies(args.policies)
    if args.action == "check":
        raw = inputs(args.directory)
        saved = capture(raw)
        reference = sql_rows(raw, rules)
        for label, rows in (
            ("saved table", simple_table(raw, rules)),
            ("nightly maxima", review(saved, rules)),
        ):
            for actual, expected in zip(rows, reference, strict=True):
                if actual != expected:
                    raise ValueError(f"{label}: {actual} disagrees with raw SQL {expected}")
        return {
            "matches_raw_sql": ["saved table", "nightly maxima"],
            "rows_per_method": len(reference),
            "archive_sha256": saved["archive_sha256"],
            "policies_sha256": digest,
            "sqlite": sqlite3.sqlite_version,
        }

    saved = open_archive(args.archive, args.expect)
    rows = review(saved, rules)
    status = "partial" if any(r["decision"] == "unmeasured" for r in rows) else "complete"
    return dict(
        format="rosalind.sky.review.v1",
        archive_sha256=saved["archive_sha256"],
        policies_sha256=digest,
        status=status,
        rows=rows,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    sub = parser.add_subparsers(dest="action", required=True)
    pack = sub.add_parser(
        "pack", help="save nightly maxima from a survey directory", allow_abbrev=False
    )
    compare = sub.add_parser("compare", help="review a saved archive offline", allow_abbrev=False)
    test = sub.add_parser("check", help="compare two summaries with raw SQLite", allow_abbrev=False)
    for cmd in (pack, test):
        cmd.add_argument(
            "directory", type=Path, help="folder with targets, visits and detections TSVs"
        )
    pack.add_argument("--out", type=Path, required=True, help="new archive JSON path")
    compare.add_argument("archive", type=Path)
    compare.add_argument("--expect", help="trusted archive SHA-256 printed by pack")
    for cmd in (compare, test):
        cmd.add_argument("--policies", type=Path, required=True, help="score and night minima TSV")
    args = parser.parse_args(argv)
    try:
        print(json.dumps(execute(args), sort_keys=True, indent=2))
    except FileExistsError:
        parser.error("archive already exists, choose a new --out path")
    except (ValueError, OSError, TypeError, KeyError, RecursionError, sqlite3.Error) as exc:
        parser.error(f"{args.action} failed. Check the input snapshot and policies. {exc}")


if __name__ == "__main__":
    main()
