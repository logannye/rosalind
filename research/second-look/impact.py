"""Measure assessed SNV recovery at a fixed number of ranked review slots per specimen."""

import argparse
import hashlib
import json
import re
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import median


ARMS = ("second_look", "caller", "counts")
KEY = "specimen contig pos ref alt"
ARM = KEY + " generated passed rank"
LABELS = ("positive", "negative", "unknown")
DECISIONS = (
    "request contig pos ref alt policy measurement decision basis "
    "depth alt_count forward reverse transition"
)
FORMAT = "rosalind.impact.v1"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def encode(data):
    return (json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def unique(items):
    result = dict(items)
    require(len(result) == len(items), "remove duplicate JSON keys")
    return result


def obj(raw):
    item = json.loads(raw, object_pairs_hook=unique)
    require(type(item) is dict, "expected a JSON object")
    return item


def sha(value):
    return isinstance(value, str) and bool(re.fullmatch("[0-9a-f]{64}", value))


def name(value):
    return isinstance(value, str) and bool(re.fullmatch("[A-Za-z0-9][A-Za-z0-9._-]{0,127}", value))


def rows(raw, header, filename):
    lines = raw.decode().splitlines()
    require(lines and lines[0].split("\t") == header.split(), f"{filename}:1: expected {header}")
    for i, line in enumerate(lines[1:], 2):
        values = line.split("\t")
        where = f"{filename}:{i}"
        require(
            len(values) == len(header.split()) and all(values), f"{where}: check TSV field count"
        )
        yield where, values


def integer(value, where):
    require(
        re.fullmatch("0|[1-9][0-9]{0,18}", value), f"{where}: expected unsigned decimal integer"
    )
    return int(value)


def study(raw):
    p = obj(raw)
    keys = "format cohort review_budget specimens methods policy policies_sha256".split()
    require(set(p) == set(keys) and p["format"] == FORMAT, "protocol.json: check v1 fields")
    require(p["cohort"] in ("synthetic", "prospective"), "declare synthetic or prospective cohort")
    require(
        type(p["review_budget"]) is int and p["review_budget"] > 0,
        "use a positive integer review_budget",
    )
    require(
        name(p["policy"]) and sha(p["policies_sha256"]), "pin a named policy and its file SHA-256"
    )
    samples = p["specimens"]
    require(
        type(samples) is dict
        and samples
        and all(name(k) and sha(v) for k, v in samples.items())
        and len(set(samples.values())) == len(samples),
        "use unique specimen IDs and archive hashes",
    )
    methods = p["methods"]
    require(
        type(methods) is dict and set(methods) == set(ARMS),
        "declare second_look, caller and counts",
    )
    for arm, method in methods.items():
        require(
            type(method) is dict
            and set(method) == {"name", "sha256"}
            and name(method["name"])
            and sha(method["sha256"]),
            f"pin the {arm} method",
        )
    require(len({m["sha256"] for m in methods.values()}) == 3, "pin three distinct method recipes")
    return p


def regions(raw, p):
    blocks = defaultdict(list)
    for loc, (sample, contig, start, end) in rows(raw, "specimen contig start end", "regions.tsv"):
        a, b = integer(start, loc), integer(end, loc)
        require(sample in p["specimens"] and name(contig) and a < b, f"{loc}: invalid region")
        blocks[sample, contig].append((a, b))
    require(
        {s for s, _ in blocks} == set(p["specimens"]), "regions.tsv: incomplete specimen roster"
    )
    for spans in blocks.values():
        spans.sort()
        require(
            all(a[1] <= b[0] for a, b in zip(spans, spans[1:])), "regions.tsv: overlapping targets"
        )
    return blocks


def inventory(raw, columns, filename, blocks):
    result, loci = {}, {}
    for loc, values in rows(raw, KEY + " " + columns, filename):
        sample, contig, pos, ref, alt, *extra = values
        key = sample, contig, integer(pos, loc), ref, alt
        require(
            ref in tuple("ACGT") and alt in tuple("ACGT") and alt != ref, f"{loc}: expected SNV"
        )
        require(
            key not in result and loci.setdefault(key[:3], ref) == ref,
            f"{loc}: duplicate allele or conflicting REF",
        )
        result[key] = (loc, extra)
    size = sum(b - a for spans in blocks.values() for a, b in spans)
    require(
        len(loci) == size and len(result) == 3 * size,
        f"{filename}: supply every frozen position and all three ALTs",
    )
    for (sample, chrom), spans in blocks.items():
        for a, b in spans:
            require(
                all((sample, chrom, i) in loci for i in range(a + 1, b + 1)),
                f"{filename}: wrong coordinate or specimen inventory",
            )
    return result


def labels(raw, blocks):
    truth = {}
    for key, (loc, (value,)) in inventory(raw, "label", "truth.tsv", blocks).items():
        require(value in LABELS, f"{loc}: expected positive, negative or unknown")
        truth[key] = value
    return truth


def key_digest(table):
    h = hashlib.sha256()
    for key in sorted(table):
        h.update(("\t".join(map(str, key)) + "\n").encode())
    return h.hexdigest()


def ranks(raw, arm, blocks, budget):
    stages, seen, passed_rows = {}, defaultdict(set), Counter()
    for key, (loc, (generated, passed, value)) in inventory(
        raw, "generated passed rank", arm + ".tsv", blocks
    ).items():
        require(
            (generated, passed) in {("0", "0"), ("1", "0"), ("1", "1")},
            f"{loc}: generation and screen flags must be nested 0/1",
        )
        if passed == "0":
            require(value == ".", f"{loc}: rank only passing candidates")
            stages[key] = "not_generated" if generated == "0" else "filtered"
        else:
            rank = integer(value, loc)
            seen[key[0]].add(rank)
            passed_rows[key[0]] += 1
            stages[key] = "reviewed" if rank <= budget else "outside_budget"
    for sample in {s for s, _ in blocks}:
        n = passed_rows[sample]
        require(
            n >= budget and seen[sample] == set(range(1, n + 1)),
            f"{arm}.tsv: need at least {budget} slots and consecutive unique ranks per specimen",
        )
    return stages


def ratio(num, den):
    return str(Fraction(num, den)) if den else None


def outcome(counts):
    positive = sum(counts[s, "positive"] for s in STAGES)
    unknown = sum(counts[s, "unknown"] for s in STAGES)
    found = counts["reviewed", "positive"]
    pending = counts["reviewed", "unknown"]
    return {
        "assessed_truth": positive,
        "truth_not_generated": counts["not_generated", "positive"],
        "truth_filtered": counts["filtered", "positive"],
        "truth_outside_budget": counts["outside_budget", "positive"],
        "truth_reviewed": found,
        "false_reviews": counts["reviewed", "negative"],
        "unknown_reviews": pending,
        "unknown_labels": unknown,
        "review_slots": sum(counts["reviewed", label] for label in LABELS),
        "assessed_recall": ratio(found, positive),
        "unknown_label_extremes": [
            ratio(found, positive + unknown - pending),
            ratio(found + pending, positive + pending),
        ],
        "stages": {s: {label: counts[s, label] for label in LABELS} for s in STAGES},
    }


STAGES = ("not_generated", "filtered", "outside_budget", "reviewed")


def contrast(deltas):
    """Two simultaneous two-sided sign intervals with per-tail error at most 1/80."""
    if None in deltas:
        return {
            "outcome": "unassessable",
            "reason": "a specimen has no assessed truth",
            "median_delta": None,
            "family_95_interval": None,
        }
    x = sorted(deltas)
    n = len(x)
    effect = median(x)
    tail, term, k = 0, 1, 0
    while (tail + term) * 80 <= 2**n:
        tail += term
        term = term * (n - k) // (k + 1)
        k += 1
    interval = [str(x[k - 1]), str(x[-k])] if k else None
    return {
        "median_delta": str(effect),
        "family_95_interval": interval,
        "outcome": "adverse" if effect < 0 else "null" if not effect else "positive",
        "clears_margin": bool(k and x[k - 1] > Fraction(1, 100)),
    }


def evaluate(p, truth, arms):
    samples = sorted(p["specimens"])
    stats, per = {}, {s: {} for s in samples}
    for arm, stages in arms.items():
        require(
            stages.keys() == truth.keys(), f"{arm}.tsv: REF or ALT differs from truth inventory"
        )
        by_sample = defaultdict(Counter)
        total = Counter()
        for key, stage in stages.items():
            by_sample[key[0]][stage, truth[key]] += 1
            total[stage, truth[key]] += 1
        stats[arm] = outcome(total)
        for s in samples:
            per[s][arm] = outcome(by_sample[s])
    comparisons = {}
    for comparator in ARMS[1:]:
        deltas = []
        for result in per.values():
            test, other = result[ARMS[0]], result[comparator]
            deltas.append(
                ratio(test["truth_reviewed"] - other["truth_reviewed"], test["assessed_truth"])
            )
        comparisons[comparator] = contrast([Fraction(d) if d is not None else None for d in deltas])
    outcomes = {x["outcome"] for x in comparisons.values()}
    verdict = next(v for v in ("unassessable", "adverse", "null", "positive") if v in outcomes)
    return {
        "cohort": p["cohort"],
        "specimens": len(per),
        "alleles": len(truth),
        "budget_per_specimen": p["review_budget"],
        "pooled": stats,
        "by_specimen": per,
        "comparisons": comparisons,
        "observed_outcome": verdict,
        "technical_accuracy": "not_evaluated",
        "independent_validation": False,
        "promotion_authorized": False,
    }


def read_revisit(directory, sample, p, policies, sources):
    summary = (directory / "summary.json").read_bytes()
    sources["revisits/" + sample + "/summary.json"] = digest(summary)
    meta = obj(summary)
    expected = {
        "format": "rosalind.second-look.revisit.v1",
        "sample": sample,
        "status": "complete",
        "policies_sha256": p["policies_sha256"],
        "archive_sha256": p["specimens"][sample],
    }
    require(
        all(meta.get(k) == v for k, v in expected.items()) and sha(meta["candidates_sha256"]),
        f"{sample}/summary.json: need the complete frozen review for this sample and policy",
    )
    table = (directory / "decisions.tsv").read_bytes()
    hashes = meta["outputs_sha256"]
    require(
        hashes["decisions.tsv"] == digest(table)
        and hashes["gaps.bed"] == digest(b"")
        and not (directory / "gaps.bed").read_bytes(),
        f"{sample}: review hashes disagree or unresolved gaps remain",
    )
    requests, groups, totals = {}, defaultdict(dict), Counter()
    states = {}
    seen = 0
    for loc, values in rows(table, DECISIONS, f"{sample}/decisions.tsv"):
        ordinal, chrom, pos, ref, alt, policy, measurement, decision, basis, *tail = values
        key = sample, chrom, integer(pos, loc), ref, alt
        index = integer(ordinal, loc)
        require(
            index == seen // len(policies) + 1
            and policy == policies[seen % len(policies)]
            and requests.setdefault(index, key) == key
            and policy not in groups[key],
            f"{loc}: restore unique requests in original ordinal and policy order",
        )
        seen += 1
        require(
            states.setdefault(key[:3], measurement) == measurement
            and measurement in ("measured", "zero_depth")
            and decision in ("pass", "fail")
            and (measurement != "zero_depth" or decision == "fail"),
            f"{loc}: require measured definitive decisions and preserve zero depth",
        )
        baseline = next(iter(groups[key].values()), decision)
        transition = (
            "stable_" + decision
            if decision == baseline
            else "gained"
            if decision == "pass"
            else "lost"
        )
        require(
            (policy != policies[0] or basis == "unchanged")
            and (measurement != "zero_depth" or basis == "unchanged")
            and basis in ("bounds", "unchanged", "empty", "joint")
            and (basis == "bounds") == (tail[:4] == ["."] * 4)
            and tail[-1] == transition,
            f"{loc}: check basis, counts and transition",
        )
        totals[decision] += 1
        totals["exact_counts"] += basis != "bounds"
        if tail[:4] != ["."] * 4:
            depth, count, fwd, rev = (integer(x, loc) for x in tail[:4])
            require(
                fwd + rev == count <= depth
                and (decision != "pass" or count > 0)
                and (measurement != "zero_depth" or depth == 0)
                and (basis != "empty" or depth == 0)
                and (basis != "unchanged" or (depth == 0) == (measurement == "zero_depth")),
                f"{loc}: contradictory counts",
            )
        groups[key][policy] = decision
    require(
        set(requests) == set(range(1, len(groups) + 1)), f"{sample}: missing or repeated requests"
    )
    canonical = "contig\tpos\tref\talt\n" + "".join(
        "\t".join(map(str, requests[i][1:])) + "\n" for i in sorted(requests)
    )
    require(
        digest(canonical.encode()) == meta["candidates_sha256"],
        f"{sample}: use the exact ordered candidate list with LF and a final newline",
    )
    require(
        type(meta["requests"]) is int
        and meta["requests"] == len(requests)
        and type(meta["gap_loci"]) is int
        and type(meta["totals"]) is dict
        and all(type(v) is int for v in meta["totals"].values())
        and meta["gap_loci"] == 0
        and meta["totals"] == dict(totals),
        f"{sample}: check summary request and outcome totals",
    )
    require(
        groups and all(list(row) == policies for row in groups.values()),
        f"{sample}: supply the chosen policy for every generated request",
    )
    return {key: row[p["policy"]] == "pass" for key, row in groups.items()}


def adapt(directory, p, blocks):
    """Join only against blinded generation and priority, never against truth."""
    policy_data = (directory / "policies.tsv").read_bytes()
    require(digest(policy_data) == p["policies_sha256"], "restore the frozen S06 policies.tsv")
    header = "name bq mapq min_depth min_alt min_strand min_fraction"
    policies = [v[0] for _, v in rows(policy_data, header, "policies.tsv")]
    require(
        2 <= len(policies) <= 64
        and len(set(policies)) == len(policies)
        and p["policy"] in policies,
        "policies.tsv: select one frozen policy from a unique S06 panel",
    )
    raw = (directory / "priority.tsv").read_bytes()
    sources = {"priority.tsv": digest(raw), "policies.tsv": digest(policy_data)}
    priorities = inventory(raw, "generated priority", "priority.tsv", blocks)
    candidates, order = {}, defaultdict(list)
    for key, (loc, (flag, rank)) in priorities.items():
        if flag == "1":
            candidates[key] = integer(rank, loc)
            order[key[0]].append(candidates[key])
        else:
            require((flag, rank) == ("0", "."), f"{loc}: noncandidate must have priority dot")
    screened, passing = {}, {}
    for sample in p["specimens"]:
        require(
            sorted(order[sample]) == list(range(1, len(order[sample]) + 1)),
            f"priority.tsv: restore consecutive unique priorities for {sample}",
        )
        results = read_revisit(directory / "revisits" / sample, sample, p, policies, sources)
        require(
            all(k in candidates for k in results) and len(results) == len(order[sample]),
            f"{sample}: S06 requests differ from the blinded generated list",
        )
        selected = sorted((k for k in results if results[k]), key=candidates.get)
        passing.update({k: i for i, k in enumerate(selected, 1)})
        screened.update(results)
    lines = ["\t".join(ARM.split())]
    for key in sorted(priorities):
        values = *key, int(key in screened), int(key in passing), passing.get(key, ".")
        lines.append("\t".join(map(str, values)))
    data = ("\n".join(lines) + "\n").encode()
    return data, sources


def process(args):
    folder = args.study
    protocol = (folder / "protocol.json").read_bytes()
    targets = (folder / "regions.tsv").read_bytes()
    p = study(protocol)
    blocks = regions(targets, p)
    frozen = {
        "format": FORMAT,
        "protocol_sha256": digest(protocol),
        "regions_sha256": digest(targets),
        "analysis_sha256": digest(Path(__file__).read_bytes()),
    }
    if args.command == "freeze":
        raw = (folder / "truth.tsv").read_bytes()
        truth = labels(raw, blocks)
        return encode(dict(frozen, truth_sha256=digest(raw), inventory_sha256=key_digest(truth)))
    lock = args.lock.read_bytes()
    require(digest(lock) == args.expect, "lock digest mismatch, use the externally pinned SHA-256")
    saved = obj(lock)
    require(
        sha(saved.get("truth_sha256"))
        and sha(saved.get("inventory_sha256"))
        and dict(
            frozen, truth_sha256=saved["truth_sha256"], inventory_sha256=saved["inventory_sha256"]
        )
        == saved,
        "frozen protocol, regions or analysis changed, restore the original inputs",
    )
    if args.command == "adapt":
        data, _ = adapt(folder, p, blocks)
        table = ranks(data, ARMS[0], blocks, p["review_budget"])
        require(key_digest(table) == saved["inventory_sha256"], "priority.tsv: REF or ALT mismatch")
        return data
    arms, hashes = {}, {}
    for arm in ARMS:
        raw = (folder / (arm + ".tsv")).read_bytes()
        arms[arm] = ranks(raw, arm, blocks, p["review_budget"])
        hashes[arm] = digest(raw)
        require(arms[arm].keys() == arms[ARMS[0]].keys(), f"{arm}.tsv: allele coverage mismatch")
    require(
        key_digest(arms[ARMS[0]]) == saved["inventory_sha256"], "frozen allele coverage mismatch"
    )
    binding = {"lock_sha256": args.expect, "arm_sha256": hashes}
    if p["cohort"] == "prospective":
        generated, sources = adapt(folder, p, blocks)
        require(
            digest(generated) == hashes["second_look"],
            "second_look.tsv: rerun adapt with the frozen S06 inputs",
        )
        binding["adapter_sha256"] = sources
    if args.command == "seal":
        return encode(binding)
    seal = digest(encode(binding))
    if p["cohort"] == "prospective" or args.sealed is not None:
        require(args.sealed == seal, "supply the matching pre-unblinding seal with --sealed")
    raw = (folder / "truth.tsv").read_bytes()
    require(digest(raw) == saved["truth_sha256"], "truth.tsv: frozen inventory changed")
    result = evaluate(p, labels(raw, blocks), arms)
    return encode(
        dict(
            result,
            **binding,
            freeze=saved,
            seal_sha256=seal,
            prior_seal_supplied=args.sealed is not None,
            methods=p["methods"],
        )
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    commands = parser.add_subparsers(dest="command", required=True)
    for cmd, help_text in (
        ("freeze", "pin the complete truth inventory and plan"),
        ("adapt", "convert complete S06 reviews and blinded priorities to an arm TSV"),
        ("seal", "commit all three prediction tables before unblinding"),
        ("score", "evaluate all arms against independent truth"),
    ):
        sub = commands.add_parser(cmd, help=help_text, allow_abbrev=False)
        sub.add_argument("study", type=Path, help="local study directory")
        if cmd != "freeze":
            sub.add_argument("--lock", type=Path, required=True, help="freeze JSON")
            sub.add_argument("--expect", required=True, help="trusted freeze SHA-256")
        if cmd == "score":
            sub.add_argument(
                "--sealed", help="prior seal SHA-256, required for prospective cohorts"
            )
        sub.add_argument("--out", type=Path, required=True, help="new file, parent must exist")
    args = parser.parse_args()
    try:
        require(not args.out.exists() and not args.out.is_symlink(), "choose a fresh --out file")
        data = process(args)
        with args.out.open("xb") as output:
            output.write(data)
    except (OSError, ValueError, TypeError, KeyError, RecursionError) as exc:
        parser.error(f"{args.command} failed. {exc}")
    if args.command == "score":
        report = obj(data)
        print(
            f"{report['cohort']} · {report['observed_outcome']} at {report['budget_per_specimen']} "
            "review slots per specimen"
        )
        for arm, values in report["pooled"].items():
            print(
                f"{arm}: {values['truth_reviewed']}/{values['assessed_truth']} assessed truth SNVs "
                f"reached review, {values['unknown_reviews']} unknown reviews"
            )
        print("Technical accuracy and independent validation remain open.")
    print(digest(data))


if __name__ == "__main__":
    main()
