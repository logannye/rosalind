"""Register consecutive requests and assess a six-arm replay in one research group."""

import argparse
import hashlib
import json
import os
import re
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import median


FORMAT = "rosalind.field-trial.v1"
ARMS = ("second_look", "incumbent", "exact", "fixed", "parquet", "full_joint")
REQUESTS = "request day specimen eligibility source cache counts off_panel archive_sha256 candidates_sha256 policies_sha256"
CAPTURES = "specimen arm status elapsed_ms active_ms stored_bytes bytes_read"
ATTEMPTS = "request arm attempt status elapsed_ms active_ms wait_ms bytes_read source_open assisted proof_sha256"
STATES = ("verified", "wrong", "timeout", "failed", "incomplete", "rejected", "unchecked")
ELIGIBILITY = ("held_out", "development", "out_of_scope")
REVIEW_CODE = {"revisit.py", "archive.py", "screening.py", "review.py", "bounds.py"}
RECOUNT_CODE = {"capture.py", "provenance.py", "remeasure.py", "observations.py"}
AUDIT_CODE = REVIEW_CODE | RECOUNT_CODE | {"audit.py", "pysam_evidence.py"}


class Invalid(ValueError):
    """Messages carry field names and row numbers only."""


def check(condition, message):
    if not condition:
        raise Invalid(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def encode(obj):
    return (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def unique(items):
    obj = dict(items)
    check(len(obj) == len(items), "Remove duplicate JSON fields.")
    return obj


def decode(raw):
    obj = json.loads(raw, object_pairs_hook=unique)
    check(type(obj) is dict, "Supply a JSON object.")
    return obj


def sha(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value)


def token(value):
    return re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}", value)


def table(raw, header, label):
    lines = raw.decode().splitlines()
    fields = header.split()
    check(lines and lines[0].split("\t") == fields, f"{label}:1: use tab-separated {header}")
    for i, line in enumerate(lines[1:], 2):
        cells = line.split("\t")
        loc = f"{label}:{i}"
        check(len(cells) == len(fields) and all(cells), f"{loc}: restore all fields.")
        yield loc, dict(zip(fields, cells, strict=True))


def numbers(row, fields, loc):
    for field in fields.split():
        check(
            re.fullmatch("0|[1-9][0-9]{0,18}", row[field]),
            f"{loc}: use a nonnegative integer for {field}.",
        )
        row[field] = int(row[field])


def method_digest(producer):
    return digest(encode({"format": "rosalind.field-code.v1", "producer": producer}))


def recipe(*, synthetic=False):
    """Pin trusted sources before enrollment, independently of any field receipt."""
    here = Path(__file__).resolve().parent
    sources = {name: here / name for name in AUDIT_CODE}
    for name in ("bounds.py", "provenance.py", "observations.py", "remeasure.py"):
        sources[name] = here.parent / "filter-sensitivity" / name
    sources["pysam_evidence.py"] = (
        here.parent.parent / "benchmarks" / "evidence" / "pysam_evidence.py"
    )
    if not all(path.is_file() for path in sources.values()):
        if synthetic:
            return digest(b"standalone synthetic rehearsal")
        raise Invalid(
            "Run recipe in a complete trusted checkout containing S06 and its raw oracle."
        )
    return method_digest({name: digest(path.read_bytes()) for name, path in sources.items()})


def register(folder):
    raw = (folder / "protocol.json").read_bytes()
    plan = decode(raw)
    check(
        set(plan)
        == set("format cohort target_requests timeout_ms retry_limit plan_sha256 methods".split())
        and plan["format"] == FORMAT
        and plan["cohort"] in ("synthetic", "field")
        and sha(plan["plan_sha256"]),
        "protocol.json: use the v1 fields and pin the external study plan.",
    )
    for field, low, high in (
        ("target_requests", 1, 100000),
        ("timeout_ms", 1, 10**12),
        ("retry_limit", 0, 10),
    ):
        check(
            type(plan[field]) is int and low <= plan[field] <= high,
            f"protocol.json: set {field} within {low}..{high}.",
        )
    methods = plan["methods"]
    check(
        type(methods) is dict
        and set(methods) == set(ARMS)
        and all(sha(v) for v in methods.values())
        and len(set(methods.values())) == len(ARMS),
        "protocol.json: pin six distinct workflow recipes by SHA-256.",
    )
    data = (folder / "development.tsv").read_bytes()
    seen = set()
    for loc, row in table(data, "specimen", "development.tsv"):
        s = row["specimen"]
        check(token(s) and s not in seen, f"{loc}: require a unique specimen token.")
        seen.add(s)
    check(seen, "development.tsv: inventory the separate pilot and all exposed specimens.")
    registration = digest(
        encode(
            {
                "plan": digest(raw),
                "development": digest(data),
                "analysis": digest(Path(__file__).read_bytes()),
            }
        )
    )
    return plan, seen, registration


def enroll(folder, plan, development, registration):
    data = (folder / "requests.tsv").read_bytes()
    rows, specimen_info, archives, dispositions = {}, {}, {}, {}
    coverage = {}
    day = 0
    rotation = Counter()
    for loc, r in table(data, REQUESTS, "requests.tsv"):
        numbers(r, "request day", loc)
        i, s = r["request"], r["specimen"]
        check(
            i == len(rows) + 1 and r["day"] >= day,
            f"{loc}: preserve consecutive request numbers from 1 and nondecreasing days.",
        )
        day = r["day"]
        check(
            token(s) and r["eligibility"] in ELIGIBILITY,
            f"{loc}: supply a specimen token and valid eligibility.",
        )
        check(
            (s in development) == (r["eligibility"] == "development")
            and dispositions.setdefault(s, r["eligibility"]) == r["eligibility"],
            f"{loc}: use one eligibility per specimen and keep each development specimen out of the holdout.",
        )
        rows[i] = r
        if r["eligibility"] != "held_out":
            check(
                all(r[k] == "." for k in REQUESTS.split()[4:]),
                f"{loc}: mask excluded request details with dots.",
            )
            continue
        source, cache = r["source"], r["cache"]
        archive = r["archive_sha256"]
        check(
            source in ("local", "archive")
            and cache in ("cold", "warm")
            and r["counts"] in ("0", "1")
            and r["off_panel"] in ("0", "1")
            and all(sha(r[k]) for k in REQUESTS.split()[-3:]),
            f"{loc}: check source, cache, counts and off-panel flags and all three input hashes.",
        )
        identity = source, cache, archive
        check(
            specimen_info.setdefault(s, identity) == identity
            and archives.setdefault(archive, s) == s,
            f"{loc}: keep one archive, source and cache per specimen, and one specimen per archive.",
        )
        check(
            coverage.setdefault((archive, r["candidates_sha256"]), r["off_panel"])
            == r["off_panel"],
            f"{loc}: keep off_panel fixed for the same parent and candidate list.",
        )
        k = rotation[source, cache] % len(ARMS)
        r["order"] = ARMS[k:] + ARMS[:k]
        rotation[source, cache] += 1
    check(
        len(rows) == plan["target_requests"],
        "requests.tsv: account for the prespecified number of consecutive arrivals, including exclusions.",
    )
    lock = encode(
        dict(format=FORMAT, registration_sha256=registration, requests_sha256=digest(data))
    )
    return rows, lock


def check_review(folder, req, a, previous, method, loc):
    """Bind a verified field result to its original S06 output and raw replay audit."""
    root = folder / "checks" / str(req["request"])
    raw = (root / "summary.json").read_bytes()
    report = decode(raw)
    receipt = (root / "audit.json").read_bytes()
    audit = decode(receipt)
    msg = f"{loc}: restore the complete matching S06 report, raw audit and access record."
    check(
        digest(receipt) == a["proof_sha256"]
        and audit["format"] == "rosalind.replay-audit.preview.v1"
        and audit["domain"] == "snv"
        and audit["archive_format"] == "rosalind.second-look.v1"
        and audit["report_sha256"] == digest(raw)
        and report["format"] == "rosalind.second-look.revisit.v1"
        and report["sample"] == req["specimen"] == audit["profile"]["sample"]
        and all(
            audit[k] == req[k] == report[k]
            for k in ("archive_sha256", "candidates_sha256", "policies_sha256")
        )
        and report["status"] == "complete"
        and report["require_counts"] is (req["counts"] == "1")
        and type(report["gap_loci"]) is int
        and report["gap_loci"] == 0,
        msg,
    )
    result, totals = audit["result"], report["totals"]
    check(
        all(type(v) is int and v >= 0 for d in (result, totals) for v in d.values())
        and result["rows"] == result["definitive"] == totals.get("pass", 0) + totals.get("fail", 0)
        and not result.get("uncertain")
        and not result.get("unmeasured")
        and totals.get("unresolved", 0) == 0
        and type(report["requests"]) is int
        and 0 < 2 * report["requests"] <= result["rows"]
        and result["rows"] % report["requests"] == 0
        and result.get("exact_counts", 0) == totals["exact_counts"] <= result["rows"]
        and (not report["require_counts"] or totals["exact_counts"] == result["rows"]),
        msg,
    )
    recounted = report["recounted_loci"]
    expected = {"gaps.bed", "decisions.tsv"}
    outputs = report["outputs_sha256"]
    check(
        type(recounted) is int
        and 0 <= recounted <= report["requests"]
        and (not recounted or a["source_open"])
        and report["input_delta_sha256"] == previous,
        msg,
    )
    check(
        req["off_panel"] == "0" or recounted or previous is not None,
        f"{loc}: off_panel requires an audited recount or an earlier verified extension.",
    )
    producer = audit["producer"]
    required = REVIEW_CODE | RECOUNT_CODE if recounted else REVIEW_CODE
    check(
        type(producer) is dict
        and set(producer) == AUDIT_CODE
        and all(sha(d) for d in producer.values())
        and method_digest(producer) == method
        and report["producer"] == {key: producer[key] for key in required},
        f"{loc}: use the registered Second Look recipe and matching review and audit code.",
    )
    if recounted:
        expected.add("delta.json")
    check(set(outputs) == expected and outputs["gaps.bed"] == digest(b""), msg)
    for name in expected:
        with (root / name).open("rb") as src:
            check(hashlib.file_digest(src, "sha256").hexdigest() == outputs[name], msg)
    return outputs.get("delta.json", previous)


def check_comparator(folder, plan, req, a, references, loc):
    i, arm = req["request"], a["arm"]
    raw = (folder / "checks" / str(i) / (arm + ".json")).read_bytes()
    record = decode(raw)
    expected = record["reference_sha256"]
    check(
        digest(raw) == a["proof_sha256"]
        and record["format"] == "rosalind.field-match.v1"
        and record["arm"] == arm
        and record["method_sha256"] == plan["methods"][arm]
        and type(record["request"]) is int
        and record["request"] == i
        and record["require_counts"] is (req["counts"] == "1")
        and all(
            record[k] == req[k]
            for k in ("specimen", "archive_sha256", "candidates_sha256", "policies_sha256")
        )
        and sha(expected)
        and expected == record["answer_sha256"] == references.setdefault(i, expected),
        f"{loc}: verify the full normalized answer and the common reference for this request.",
    )


def recordings(folder, plan, eligible):
    specimens = {r["specimen"] for r in eligible.values()}
    captures = {}
    for loc, row in table((folder / "captures.tsv").read_bytes(), CAPTURES, "captures.tsv"):
        key = row["specimen"], row["arm"]
        check(
            key[0] in specimens
            and key[1] in ARMS
            and key not in captures
            and row["status"] in ("ok", "failed"),
            f"{loc}: supply at most one capture per held-out specimen and arm.",
        )
        numbers(row, "elapsed_ms active_ms stored_bytes bytes_read", loc)
        check(row["active_ms"] <= row["elapsed_ms"], f"{loc}: active time exceeds capture time.")
        captures[key] = row
    events = defaultdict(list)
    last = (0, 0)
    deltas, references = {}, {}
    for loc, a in table((folder / "attempts.tsv").read_bytes(), ATTEMPTS, "attempts.tsv"):
        numbers(
            a, "request attempt elapsed_ms active_ms wait_ms bytes_read source_open assisted", loc
        )
        i, arm, status = a["request"], a["arm"], a["status"]
        check(
            i in eligible and arm in ARMS and status in STATES,
            f"{loc}: match a held-out request, known arm and outcome.",
        )
        req = eligible[i]
        order = i, req["order"].index(arm)
        history = events[i, arm]
        check(
            order >= last
            and a["attempt"] == len(history) + 1
            and len(history) <= plan["retry_limit"]
            and (not history or history[-1]["status"] not in ("verified", "wrong")),
            f"{loc}: follow the frozen order and number attempts from 1. Never retry a verified or wrong answer.",
        )
        last = order
        elapsed = a["elapsed_ms"]
        check(
            a["source_open"] in (0, 1)
            and a["assisted"] in (0, 1)
            and a["active_ms"] + a["wait_ms"] <= elapsed
            and (status != "verified" or 0 < elapsed <= plan["timeout_ms"])
            and (status != "timeout" or elapsed >= plan["timeout_ms"]),
            f"{loc}: check access flags, non-overlapping timing components and timeout.",
        )
        sample = req["specimen"]
        if status == "verified":
            check(
                sha(a["proof_sha256"]) and (arm != "exact" or a["source_open"]),
                f"{loc}: verify the complete answer against raw observations and record exact rerun access.",
            )
            check(
                captures.get((sample, arm), {}).get("status") != "failed" or a["source_open"],
                f"{loc}: after a failed capture, verify with source access or report an incomplete answer.",
            )
            if plan["cohort"] == "field" and arm == "second_look":
                deltas[sample] = check_review(
                    folder, req, a, deltas.get(sample), plan["methods"][arm], loc
                )
            elif plan["cohort"] == "field":
                check_comparator(folder, plan, req, a, references, loc)
        else:
            check(a["proof_sha256"] == ".", f"{loc}: use dot for unverified attempts.")
        history.append(a)
    return captures, events


def summarize(selected, arm, captures, events):
    specimens = Counter(r["specimen"] for r in selected.values())
    cap = [captures[s, arm] for s in specimens if (s, arm) in captures]
    groups = [events.get((i, arm), []) for i in selected]
    observed = [a for group in groups for a in group]
    outcomes = Counter(g[-1]["status"] if g else "missing" for g in groups)
    attempts = Counter(a["status"] for a in observed)
    verified = [g for g in groups if g and g[-1]["status"] == "verified"]
    offline = [g for g in verified if not any(a["source_open"] for a in g)]
    active = sum(r["active_ms"] for r in cap + observed)
    capture_ms = sum(c["elapsed_ms"] for c in cap)
    review_ms = sum(a["elapsed_ms"] for a in observed)
    return dict(
        eligible_requests=len(groups),
        specimens=len(specimens),
        one_off_specimens=sum(v == 1 for v in specimens.values()),
        off_panel_requests=sum(r["off_panel"] == "1" for r in selected.values()),
        counts_requested=sum(r["counts"] == "1" for r in selected.values()),
        outcomes={k: outcomes[k] for k in (*STATES, "missing")},
        attempts={k: attempts[k] for k in STATES},
        total_attempts=len(observed),
        retries=len(observed) - sum(bool(g) for g in groups),
        source_access_requests=sum(any(a["source_open"] for a in g) for g in groups),
        assisted_requests=sum(any(a["assisted"] for a in g) for g in groups),
        verified_offline=len(offline),
        verified_offline_counts=sum(selected[g[-1]["request"]]["counts"] == "1" for g in offline),
        verified_offline_unassisted=sum(not any(a["assisted"] for a in g) for g in offline),
        failed_captures=sum(c["status"] == "failed" for c in cap),
        missing_captures=len(specimens) - len(cap),
        capture_ms=capture_ms,
        review_ms=review_ms,
        elapsed_with_capture_ms=capture_ms + review_ms,
        wait_ms=sum(a["wait_ms"] for a in observed),
        active_ms=active,
        active_minutes=str(Fraction(active, 60000)),
        stored_bytes=sum(c["stored_bytes"] for c in cap),
        bytes_read=sum(a["bytes_read"] for a in observed + cap),
    )


def interval(values):
    """Five simultaneous two-sided specimen sign intervals. Per-tail error <= 1/200."""
    ordered = sorted(values)
    n = len(ordered)
    term, tail, k = 1, 0, 0
    while (tail + term) * 200 <= 2**n:
        tail += term
        term = term * (n - k) // (k + 1)
        k += 1
    center = median(ordered)
    return dict(
        specimens=n,
        median_saving=str(center),
        family_95_interval=[str(ordered[k - 1]), str(ordered[-k])] if k else None,
        clears_time_threshold=bool(k and ordered[k - 1] > 0 and center >= Fraction(1, 4)),
    )


def score(folder, plan, rows):
    eligible = {i: r for i, r in rows.items() if r["eligibility"] == "held_out"}
    captures, events = recordings(folder, plan, eligible)

    def arm_summary(selection):
        return {arm: summarize(selection, arm, captures, events) for arm in ARMS}

    aggregate = arm_summary(eligible)
    by_condition = {}
    for source in ("local", "archive"):
        for cache in ("cold", "warm"):
            selected = {
                i: r for i, r in eligible.items() if r["source"] == source and r["cache"] == cache
            }
            if selected:
                by_condition[source + "_" + cache] = arm_summary(selected)
    eligibility = Counter(r["eligibility"] for r in rows.values())
    reasons = []
    if not eligible:
        reasons.append("no_eligible_requests")
    if any(a["outcomes"]["wrong"] for a in aggregate.values()):
        reasons.append("stop_wrong_answer")
    if any(a["outcomes"]["verified"] != len(eligible) for a in aggregate.values()):
        reasons.append("incomplete_comparison")
    if any(a["missing_captures"] or a["failed_captures"] for a in aggregate.values()):
        reasons.append("incomplete_capture_accounting")
    contrasts = {}
    if not reasons:
        totals = Counter({k: v["elapsed_ms"] for k, v in captures.items()})
        for (i, arm), group in events.items():
            totals[eligible[i]["specimen"], arm] += sum(a["elapsed_ms"] for a in group)
        specimens = {r["specimen"] for r in eligible.values()}
        for rival in ARMS[1:]:
            contrasts[rival] = interval(
                [1 - Fraction(totals[s, ARMS[0]], totals[s, rival]) for s in specimens]
            )
        if not all(c["clears_time_threshold"] for c in contrasts.values()):
            reasons.append("time_gain_or_precision_insufficient")
        if (
            aggregate["second_look"]["verified_offline"]
            <= aggregate["incumbent"]["verified_offline"]
        ):
            reasons.append("no_offline_gain_over_incumbent")
        if (
            aggregate["second_look"]["assisted_requests"]
            or aggregate["second_look"]["active_ms"] > aggregate["incumbent"]["active_ms"]
        ):
            reasons.append("assistance_or_extra_active_time")
    if plan["cohort"] == "synthetic":
        reasons.append("synthetic_control_only")
    return dict(
        format=FORMAT,
        cohort=plan["cohort"],
        registered_requests=len(rows),
        arrival_span_days=rows[len(rows)]["day"] - rows[1]["day"],
        eligibility={k: eligibility[k] for k in ELIGIBILITY},
        arms=aggregate,
        by_condition=by_condition,
        paired_elapsed=contrasts,
        holds=reasons,
        next_step="retain_incumbent" if reasons else "independent_review",
        adoption_verified=False,
        promotion_authorized=False,
    )


def write(path, data):
    check(
        path.parent.is_dir() and not path.exists() and not path.is_symlink(),
        "Choose a fresh output path inside an existing private directory.",
    )
    with os.fdopen(os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "wb") as dst:
        dst.write(data)


def tsv(header, records):
    lines = ["\t".join(header.split())] + ["\t".join(map(str, row)) for row in records]
    return ("\n".join(lines) + "\n").encode()


def demo(folder):
    """Handwritten times illustrate the accounting and never count as field evidence."""
    folder.mkdir(mode=0o700)

    def pin(text):
        return digest(text.encode())

    plan = dict(
        format=FORMAT,
        cohort="synthetic",
        target_requests=5,
        retry_limit=1,
        timeout_ms=60000,
        plan_sha256=pin("synthetic"),
        methods={arm: pin(arm) for arm in ARMS},
    )
    plan["methods"]["second_look"] = recipe(synthetic=True)
    write(folder / "protocol.json", encode(plan))
    write(folder / "development.tsv", b"specimen\npilot\n")
    requests = [(1, 0, "pilot", "development", *["."] * 7)]
    for i, s in ((2, "sample_A"), (3, "sample_B"), (4, "sample_A")):
        source, cache = ("local", "warm") if i == 3 else ("archive", "cold")
        requests.append(
            (
                i,
                i - 1,
                s,
                "held_out",
                source,
                cache,
                int(i == 4),
                int(i == 4),
                pin(s),
                pin(str(i)),
                pin("rules"),
            )
        )
    requests.append((5, 31, "sample_C", "out_of_scope", *["."] * 7))
    write(folder / "requests.tsv", tsv(REQUESTS, requests))
    caps = []
    for s in ("sample_A", "sample_B"):
        for arm in ARMS:
            ms = 0 if arm == "exact" else 3000
            caps.append((s, arm, "ok", ms, ms // 10, ms * 100, ms * 500))
    write(folder / "captures.tsv", tsv(CAPTURES, caps))
    attempts = []
    for i in (2, 3, 4):
        order = ARMS[1:] + ARMS[:1] if i == 4 else ARMS
        for arm in order:
            if (i, arm) == (4, "parquet"):
                continue
            retry = (i, arm) == (3, "second_look")
            if retry:
                attempts.append((i, arm, 1, "failed", 1000, 300, 100, 512, 1, 1, "."))
            status = "verified"
            if (i, arm) == (4, "fixed"):
                status = "incomplete"
            if (i, arm) == (2, "full_joint"):
                status = "timeout"
            elapsed = 60000 if status == "timeout" else 4000 if arm == "second_look" else 8000
            proof = pin(str(i) + arm) if status == "verified" else "."
            opened = int(arm in ("exact", "incumbent") or (i, arm) == (4, "second_look"))
            attempts.append(
                (i, arm, 1 + retry, status, elapsed, 1000, 2000 * opened, 8192, opened, 0, proof)
            )
    write(folder / "attempts.tsv", tsv(ATTEMPTS, attempts))


def run(args):
    if args.command == "recipe":
        print(recipe())
        return
    if args.command == "demo":
        demo(args.out)
        print("Synthetic ledgers created. Use register, freeze and score.")
        return
    folder = args.study
    plan, development, registration = register(folder)
    if args.command == "register":
        print(registration)
        return
    if args.command == "freeze":
        check(
            args.registered == registration
            or (args.registered is None and plan["cohort"] == "synthetic"),
            "Restore the independently recorded registration with --registered.",
        )
    rows, lock = enroll(folder, plan, development, registration)
    if args.command == "freeze":
        write(args.out, lock)
        print(digest(lock))
        return
    check(
        args.expect == digest(lock) and args.lock.read_bytes() == lock,
        "Frozen enrollment changed. Restore the registered inputs, lock and prior --expect digest.",
    )
    if args.command == "sheet":
        records = [
            (i, arm, 1, *(["."] * 8)) for i, r in rows.items() if "order" in r for arm in r["order"]
        ]
        write(args.out, tsv(ATTEMPTS, records))
        print("Fill the scheduled attempts. Remove unattempted rows to record missing work.")
        return
    report = score(folder, plan, rows)
    write(args.out, encode(report))
    tested = report["arms"]["second_look"]
    print(f"{report['cohort']} · {report['registered_requests']} registered requests")
    if tested["eligible_requests"]:
        print(
            f"Second Look verified offline on {tested['verified_offline']}/{tested['eligible_requests']} eligible requests."
        )
    else:
        print("No eligible requests. Offline completion is undefined.")
    print("Retain incumbent." if report["holds"] else "Ready for independent review.")
    if report["holds"]:
        for reason in report["holds"]:
            print(" • " + reason.replace("_", " "))


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    subs = parser.add_subparsers(dest="command", required=True)
    subs.add_parser(
        "recipe",
        help="pin Second Look and its auditor from the trusted repository",
        allow_abbrev=False,
    )
    for name, help_text in (
        ("demo", "create synthetic controls in a new directory"),
        ("register", "print a digest of the plan, development roster and analyzer"),
        ("freeze", "pin the consecutive request ledger before replay"),
        ("sheet", "write blank attempts in the frozen replay order"),
        ("score", "write a private aggregate report, including unfinished work"),
    ):
        sub = subs.add_parser(name, help=help_text, allow_abbrev=False)
        if name != "demo":
            sub.add_argument("study", type=Path, help="local study directory")
        if name != "register":
            sub.add_argument("--out", required=True, type=Path, help="new output path")
        if name == "freeze":
            sub.add_argument(
                "--registered", help="registration SHA-256, required for a field study"
            )
        if name in ("sheet", "score"):
            sub.add_argument("--lock", required=True, type=Path, help="frozen enrollment JSON")
            sub.add_argument("--expect", required=True, help="independently recorded lock SHA-256")
    args = parser.parse_args()
    try:
        run(args)
    except Invalid as exc:
        parser.error(str(exc))
    except OSError:
        parser.error(
            "Check private study files, required audit inputs and fresh writable destination."
        )
    except (TypeError, ValueError, KeyError, AttributeError, RecursionError):
        parser.error("Invalid study or audit data. Restore the v1 schema and UTF-8 files.")


if __name__ == "__main__":
    main()
