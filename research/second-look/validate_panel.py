"""Check the three protocol bundles and two exploratory strategies against direct BAM observations."""

import argparse
import csv
import gzip
import itertools
import json
import platform
import runpy
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import blake3
import pysam


HERE = Path(__file__).resolve().parent
CLI = HERE / "review.py"
POLICIES = HERE / "policies.tsv"
PILOT = HERE.parent / "filter-sensitivity"
CHECKS = runpy.run_path(str(PILOT / "validate_hg002.py"))
sha256 = CHECKS["sha256"]
TSV = CHECKS["COLD"]
BAM = CHECKS["BAM"]
HEADER = (
    "contig pos ref alt policy decision basis depth alt_count forward reverse transition".split()
)
METRICS = "pass fail unresolved exact stable_pass stable_fail gained lost".split()
PROTOCOL_ARMS = ("0", "2", "none")
EXPLORATORY_ARMS = ("1", "targeted")


def policies():
    if sha256(POLICIES) != "0647c4abce9f637e3dc5e044c2a016d5142dcf02a11b21e572c3a2ccccbdf149":
        raise ValueError("policies.tsv: restore the five frozen panel policies")
    names = ["original", "stricter", "strands", "exclusion", "singleton"]
    with POLICIES.open() as source:
        data = csv.reader(source, delimiter="\t")
        if next(data) != "name bq mapq min_depth min_alt min_strand min_fraction".split():
            raise ValueError("policies.tsv: restore the protocol header")
        screens = {}
        for name, row in zip(names, data, strict=True):
            if len(row) != 7 or row[0] != name:
                raise ValueError(f"policies.tsv:{data.line_num}: expected the {name} policy")
            screens[name] = CHECKS["Screen"](*map(int, row[1:6]), row[6])
    return screens


def joint_oracle(oracle, bam, chrom, pos, ref):
    """Rebuild all joint cells with the benchmark's CIGAR traversal and fixed 20/20 floors."""
    joint = Counter()
    for read in bam.fetch(chrom, pos, pos + 1):
        if read.is_unmapped:
            continue
        q = oracle["query_position"](read, pos)
        if q is None or oracle["first_failure"](read, q, 20, 20):
            continue
        qualities = read.query_qualities
        if qualities is None or not 20 <= qualities[q] <= 93:
            continue
        base = read.query_sequence[q].upper()
        if base == "=":
            base = ref
        if base in "ACGT":
            joint[base, int(read.is_reverse), qualities[q], read.mapping_quality] += 1
    return [[*cell, n] for cell, n in sorted(joint.items())]


def recount(root, screens):
    """The earlier independent driver checks HG002 read groups, BED order and all 34 TSV fields."""
    rows = CHECKS["recount"](root)
    oracle = runpy.run_path(str(CHECKS["ORACLE"]))
    extra = {(s.bq, s.mapq) for s in screens.values()} - {(20, 20), (30, 40)}
    result = []
    with pysam.AlignmentFile(root / BAM, "rb", index_filename=str(root / (BAM + ".bai"))) as bam:
        for chrom, pos, ref, old, strict in rows:
            measured = {(20, 20): old, (30, 40): strict}
            joint = joint_oracle(oracle, bam, chrom, pos, ref)
            for bq, mq in sorted(extra):
                counts = Counter()
                for base, rev, b, m, n in joint:
                    if b >= bq and m >= mq:
                        counts["callable_depth"] += n
                        counts[base.lower()] += n
                        counts[base.lower() + ("_rev" if rev else "_fwd")] += n
                measured[bq, mq] = counts
            result.append((chrom, pos + 1, ref, measured, joint))
    return result


def inspect_row(row, where, key, before, passed, counts, must_decide, detailed):
    if len(row) != len(HEADER) or row[:5] != key:
        raise ValueError(f"{where}: expected one ordered decision per position, ALT and policy")
    decision, basis = row[5:7]
    if decision not in ("pass" if passed else "fail", "unresolved"):
        raise ValueError(f"{where}: decision disagrees with independent BAM")
    changed = ("gained" if passed else "lost") if before != passed else "stable_" + decision
    if decision == "unresolved":
        if must_decide:
            raise ValueError(f"{where}: unresolved decision inside the promised support range")
        changed = "unresolved"
    if row[-1] != changed:
        raise ValueError(f"{where}: compare transition with the first policy")
    exact = row[7:11] != ["."] * 4
    if basis not in ("unchanged", "joint", "empty", "bounds") or exact != (basis != "bounds"):
        raise ValueError(f"{where}: only a bounds-based result should omit counts")
    if basis == "joint" and not detailed:
        raise ValueError(f"{where}: no joint counts were retained at this locus")
    if exact and (row[7:11] != list(map(str, counts)) or decision == "unresolved"):
        raise ValueError(f"{where}: exact counts must match the direct BAM recount")
    if detailed and not exact:
        raise ValueError(f"{where}: detailed locus missing exact counts")
    return decision, changed, exact


def observe(pack, report, reference, screens, cutoff, targeted=None):
    with (pack / "manifest.json").open() as source:
        manifest = json.load(source)
    expected = {"loci": len(reference), "detailed_loci": 0, "detailed_observations": 0}
    fields = (
        METRICS
        + "oracle_pass oracle_gained oracle_lost quality_only_gained quality_only_lost".split()
    )
    stats = {name: Counter(dict.fromkeys(fields, 0)) for name in screens}
    unresolved = set()
    with (
        (report / "decisions.tsv").open() as source,
        gzip.open(pack / "evidence.jsonl.gz") as saved,
    ):
        data = csv.reader(source, delimiter="\t")
        if next(data) != HEADER:
            raise ValueError("decisions.tsv: expected the complete panel review schema")
        for i, (chrom, pos, ref, measured, joint) in enumerate(reference, 1):
            old = measured[20, 20]
            alts = "ACGT".replace(ref, "")
            detailed = cutoff is not None and max(old[a.lower()] for a in alts) >= cutoff
            if targeted is not None:
                detailed = (chrom, pos) in targeted
            if detailed:
                expected["detailed_loci"] += 1
                expected["detailed_observations"] += old["callable_depth"]
            packed = json.loads(next(saved, b"null"))
            strands = [old[b + suffix] for b in "acgt" for suffix in ("_fwd", "_rev")]
            margins = []
            for field in ("base_quality_histogram", "mapping_quality_histogram"):
                bins = [] if old[field] == "." else old[field].split(",")
                margins.append([list(map(int, pair.split(":"))) for pair in bins])
            if packed != [chrom, pos, ref, strands, *margins, joint if detailed else None]:
                raise ValueError(f"evidence.jsonl.gz:{i}: check locus, margins and joint cells")
            for alt in alts:
                base = alt.lower()
                before = screens["original"].passes(old, base)
                for name, screen in screens.items():
                    fresh = measured[screen.bq, screen.mapq]
                    counts = (
                        fresh["callable_depth"],
                        fresh[base],
                        fresh[base + "_fwd"],
                        fresh[base + "_rev"],
                    )
                    passed = screen.passes(fresh, base)
                    key = [chrom, str(pos), ref, alt, name]
                    within = cutoff is not None and screen.alt >= cutoff
                    row = next(data, [])
                    decision, transition, exact = inspect_row(
                        row,
                        f"decisions.tsv:{data.line_num}",
                        key,
                        before,
                        passed,
                        counts,
                        within
                        or detailed
                        or targeted is not None
                        or (screen.bq, screen.mapq) == (20, 20),
                        detailed,
                    )
                    totals = stats[name]
                    totals[decision] += 1
                    if transition == "unresolved":
                        unresolved.add((chrom, pos))
                    else:
                        totals[transition] += 1
                    totals["exact"] += exact
                    totals["oracle_pass"] += passed
                    if before != passed:
                        totals["oracle_gained" if passed else "oracle_lost"] += 1
                    if screen.passes(old, base) != passed:
                        totals["quality_only_gained" if passed else "quality_only_lost"] += 1
        if next(data, None) is not None:
            raise ValueError(f"decisions.tsv:{data.line_num}: extra row after final policy")
        if next(saved, None) is not None:
            raise ValueError("evidence.jsonl.gz: unexpected extra locus")
    identity = {"sample": "HG002", "retain_alt": cutoff, "bq": 20, "mapq": 20}
    if targeted is not None and manifest["target_policies"].encode() != POLICIES.read_bytes():
        raise ValueError("manifest.json: policies differ from the planned review")
    for key, value in (expected | identity).items():
        if type(manifest.get(key)) is not type(value) or manifest[key] != value:
            raise ValueError(f"manifest.json: check {key} against the original panel")
    bed = [f"{c}\t{p - 1}\t{p}" for c, p in sorted(unresolved)]
    if (report / "remeasure.bed").read_text().splitlines() != bed:
        raise ValueError("remeasure.bed: expected each unresolved locus once across all policies")
    summary = json.loads((report / "summary.json").read_text())
    if (
        summary["sample"] != "HG002"
        or summary["remeasure_loci"] != len(bed)
        or summary["archive_sha256"] != manifest["archive_sha256"]
    ):
        raise ValueError("summary.json: check the archive identity, sample and fallback count")
    for name, entry in zip(screens, summary["policies"], strict=True):
        for key in METRICS:
            if entry["name"] != name or entry[key] != stats[name][key]:
                raise ValueError(f"summary.json: check policy {name} and its {key} total")
    for name, recorded in summary["outputs_sha256"].items():
        if (
            name not in ("decisions.tsv", "report.html", "remeasure.bed")
            or sha256(report / name) != recorded
        ):
            raise ValueError("summary.json: incorrect file or digest")
    return {**expected, "remeasure_loci": len(bed), "policies": stats}, unresolved


def inventory(folder):
    files = {}
    for path in sorted(folder.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"{path.name}: expected a self-contained artifact")
        if path.is_file():
            files[str(path.relative_to(folder))] = {
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
    return {"bytes": sum(f["bytes"] for f in files.values()), "files": files}


def check_focus(work, pack, report, screens):
    focus = work / "worklist"
    subprocess.run(
        [
            sys.executable,
            "-B",
            "-S",
            CLI,
            "compare",
            pack,
            "--policies",
            POLICIES,
            "--focus",
            "--out",
            focus,
        ],
        cwd=work,
        env={"HOME": str(work), "TMPDIR": str(work)},
        check=True,
        stdout=subprocess.DEVNULL,
    )
    omitted = 0
    with (report / "decisions.tsv").open() as full, (focus / "decisions.tsv").open() as projected:
        if next(full) != next(projected):
            raise ValueError("focused table header changed")
        while block := list(itertools.islice(full, len(screens))):
            if all(line.split("\t")[5] == "fail" for line in block):
                omitted += 1
            elif list(itertools.islice(projected, len(screens))) != block:
                raise ValueError("focused table lost or changed a review decision")
        if next(projected, None) is not None:
            raise ValueError("focused table added an unexpected decision")
    original = json.loads((report / "summary.json").read_text())
    result = json.loads((focus / "summary.json").read_text())
    if (
        not result["focused"]
        or result["omitted_all_fail_alts"] != omitted
        or result["policies"] != original["policies"]
        or (focus / "remeasure.bed").read_bytes() != (report / "remeasure.bed").read_bytes()
    ):
        raise ValueError("focused view changed denominators, unresolved sites, or policy totals")
    return dict(omitted_all_fail_alts=omitted, **inventory(focus))


def run_arm(root, work, arm, reference, screens, targeted):
    pack, report = work / "bundle", work / "report"
    with TemporaryDirectory(dir=work) as inputs:
        raw = Path(inputs)
        for name in (TSV, TSV + ".manifest.json", BAM, BAM + ".bai"):
            shutil.copyfile(root / name, raw / Path(name).name)
        subprocess.run(
            [
                sys.executable,
                "-B",
                CLI,
                "pack",
                raw / Path(TSV).name,
                "--bam",
                raw / Path(BAM).name,
                *(["--retain-alt", arm] if targeted is None else ["--for-policies", POLICIES]),
                "--out",
                pack,
            ],
            cwd=work,
            check=True,
            stdout=subprocess.DEVNULL,
        )
    retained = inventory(pack)
    subprocess.run(
        [sys.executable, "-B", "-S", CLI, "compare", pack, "--policies", POLICIES, "--out", report],
        cwd=work,
        env={"HOME": str(work), "TMPDIR": str(work)},
        check=True,
        stdout=subprocess.DEVNULL,
    )
    if retained != inventory(pack):
        raise ValueError("Review changed the packed bundle. Keep saved measurements immutable.")
    stats, unresolved = observe(
        pack, report, reference, screens, int(arm) if arm.isdigit() else None, targeted
    )
    focused = check_focus(work, pack, report, screens)
    return {
        **stats,
        "retained": retained,
        "query_outputs": inventory(report),
        "focus": focused,
    }, unresolved


def sources():
    paths = [CHECKS["ORACLE"], HERE / "PROTOCOL.md", POLICIES, PILOT / "validate_hg002.py"]
    paths.extend(p for p in HERE.glob("*.py") if not p.name.startswith("test_"))
    paths.extend(
        PILOT / name for name in ("bounds.py", "observations.py", "provenance.py", "remeasure.py")
    )
    return {str(p.relative_to(HERE.parents[1])): sha256(p) for p in paths}


def validate(root):
    versions = sources()
    CHECKS["check_inputs"](root)
    screens = policies()
    reference = recount(root, screens)
    prediction = json.loads(
        subprocess.check_output(
            [sys.executable, "-B", CLI, "plan", root / TSV, "--policies", POLICIES]
        )
    )
    arms = {}
    summary_holes = None
    for arm in PROTOCOL_ARMS + EXPLORATORY_ARMS:
        with TemporaryDirectory() as work:
            if arm == "targeted" and summary_holes is None:
                raise ValueError("run summaries before the exploratory targeted check")
            arms[arm], holes = run_arm(
                root,
                Path(work),
                arm,
                reference,
                screens,
                summary_holes if arm == "targeted" else None,
            )
            if arm == "none":
                summary_holes = holes
            if arm == "targeted":
                estimate = prediction["for_policies"]
            else:
                estimate = next(
                    opt for opt in prediction["options"] if (str(opt["retain_alt"]).lower() == arm)
                )
                if estimate["unresolved_loci"] != len(holes) or any(
                    estimate["unresolved_by_policy"][name] != stats["unresolved"]
                    for name, stats in arms[arm]["policies"].items()
                ):
                    raise ValueError(
                        f"{arm}: predicted unresolved results disagree with observation"
                    )
            if any(
                estimate[field] != arms[arm][field]
                for field in ("detailed_loci", "detailed_observations")
            ):
                raise ValueError(f"{arm}: plan disagrees with actual retained detail")
    CHECKS["check_inputs"](root)
    if sources() != versions:
        raise ValueError("Validation sources changed during the check. Rerun with fixed files.")
    return {
        "code_sha256": versions,
        "input_sha256": CHECKS["PINS"],
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "blake3": blake3.__version__,
            "pysam": pysam.__version__,
        },
        "targets": 20,
        "alleles_per_policy": 3 * len(reference),
        "protocol_arms": PROTOCOL_ARMS,
        "exploratory_arms": EXPLORATORY_ARMS,
        "policies": {name: screen._asdict() for name, screen in screens.items()},
        "arms": arms,
        "predicted": prediction,
        "wrong_definite": 0,
        "incorrect_exact_counts": 0,
        "supported_unresolved": 0,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="local 2026-09-18 validation cache")
    parser.add_argument("--out", type=Path, required=True, help="new aggregate JSON file")
    args = parser.parse_args()
    if args.out.suffix != ".json" or args.out.exists() or args.out.is_symlink():
        parser.error("choose a new .json path for --out")
    result = validate(args.root.resolve())
    with args.out.open("x", encoding="utf-8") as output:
        output.write(json.dumps(result, indent=2, sort_keys=True) + "\n")
