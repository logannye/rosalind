"""Replay all HG002 panel alleles in reverse order and check every answer against raw reads."""

import argparse
import json
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

import archive
import validate_panel as panel
from archive import check

HERE = Path(__file__).resolve().parent


def command(script, *args, offline=False):
    subprocess.run(
        [sys.executable, "-B", *(["-E", "-S"] if offline else []), HERE / script, *args],
        check=True,
        stdout=sys.stderr,
    )


def summary(path):
    return json.loads((path / "summary.json").read_bytes())


def verify(root, work):
    code = panel.sources()
    panel.CHECKS["check_inputs"](root)
    panel.policies()
    tsv, bam = root / panel.TSV, root / panel.BAM
    with tsv.open() as source:
        next(source)
        sites = [line.split("\t")[:3] for line in source]
    check(len(sites) == 10000, "restore the 10,000 measured positions")
    candidates = work / "candidates.tsv"
    with candidates.open("x") as out:
        out.write("contig\tpos\tref\talt\n")
        for c, p, ref in reversed(sites):
            for alt in "TGCA":
                if alt != ref:
                    out.write(f"{c}\t{p}\t{ref}\t{alt}\n")
    saved = work / "saved"
    command("review.py", "pack", tsv, "--retain-alt", "none", "--out", saved)
    key = archive.manifest(saved)["archive_sha256"]
    args = [saved, "--expect", key, "--candidates", candidates, "--policies", panel.POLICIES]
    raw = ["--bam", bam, "--receipt", str(tsv) + ".manifest.json"]
    partial, filled, again = work / "partial", work / "filled", work / "offline"
    command("revisit.py", *args, "--out", partial, offline=True)
    command("revisit.py", *args, *raw, "--require-complete", "--out", filled)
    first, last = summary(partial), summary(filled)
    delta = filled / "delta.json"
    command(
        "revisit.py",
        *args,
        "--delta",
        delta,
        "--delta-sha256",
        archive.digest(delta),
        "--require-complete",
        "--out",
        again,
        offline=True,
    )
    check(archive.manifest(saved, key)["detailed_loci"] == 0, "primary archive changed")
    gaps = set()
    changes = 0
    with (partial / "decisions.tsv").open() as old, (again / "decisions.tsv").open() as new:
        check(next(old) == next(new), "review schema changed")
        for before, after in zip(old, new, strict=True):
            a, b = before.split("\t"), after.split("\t")
            check(a[:7] == b[:7] and b[7] in ("pass", "fail"), "request lost or incomplete")
            if a[7] == "unresolved":
                gaps.add((a[1], int(a[2])))
                changes += 1
            else:
                check(a[7] == b[7] and a[-1] == b[-1], "definitive decision changed")
            if a[9] != ".":
                check(a[9:13] == b[9:13], "exact counts changed")
    expected = "".join(f"{c}\t{p - 1}\t{p}\n" for c, p in sorted(gaps))
    records = json.loads(delta.read_bytes())["rows"]
    check(
        (partial / "gaps.bed").read_text() == expected
        and [(r[0], r[1]) for r in records] == sorted(gaps)
        and len(gaps) == first["gap_loci"] == last["recounted_loci"] == 58,
        "wrong extension scope",
    )
    for name in ("decisions.tsv", "gaps.bed"):
        check(
            archive.digest(filled / name) == archive.digest(again / name), "offline replay diverged"
        )
    audit = work / "audit"
    command("audit.py", "snv", *args, *raw, "--evidence", tsv, "--report", filled, "--out", audit)
    checked = json.loads((audit / "audit.json").read_bytes())
    check(
        checked["result"]["definitive"] == checked["result"]["rows"] == 150000,
        "expected 150,000 definite answers",
    )
    panel.CHECKS["check_inputs"](root)
    check(code == panel.sources(), "source files changed, rerun on a fixed revision")
    return dict(
        scope="Exposed single HG002 window, technical decisions only",
        python=platform.python_version(),
        platform=platform.platform(),
        code_sha256=code,
        archive_sha256=key,
        candidates_sha256=archive.digest(candidates),
        requests=first["requests"],
        initial=first["totals"],
        resolved=changes,
        remeasured_positions=len(gaps),
        delta_bytes=delta.stat().st_size,
        replay_identical=True,
        final=last["totals"],
        outputs_sha256=last["outputs_sha256"],
        audit=checked,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="local 2026-09-18 cache")
    parser.add_argument("--out", type=Path, required=True, help="new aggregate JSON")
    options = parser.parse_args()
    if options.out.exists():
        parser.error("choose a new destination")
    with tempfile.TemporaryDirectory() as folder:
        result = verify(options.root.resolve(), Path(folder))
    with options.out.open("x") as output:
        json.dump(result, output, indent=2, sort_keys=True)
        output.write("\n")
