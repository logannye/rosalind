#!/usr/bin/env python3
"""Revisit sequencing evidence. Start with a checked synthetic example, entirely offline."""

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "research/second-look"
COMMANDS = {
    "plan": ("review.py", "plan", "estimate which measurements a later review will need"),
    "pack": ("review.py", "pack", "save a named-sample archive from a verified evidence table"),
    "verify": ("review.py", "verify", "verify an archive and all of its measured positions"),
    "compare": ("review.py", "compare", "compare screens across a stored panel"),
    "revisit": ("revisit.py", None, "review an ordered candidate list and locate gaps"),
    "cohort": ("cohort.py", None, "count support across a pinned specimen roster"),
    "audit": ("audit.py", None, "check saved results against fresh observations"),
    "trial": ("field_trial.py", None, "evaluate local repeat requests against alternatives"),
    "impact": ("impact.py", None, "compare research methods at a fixed review budget"),
    "sky": ("astronomy.py", None, "try distinct observing nights on a synthetic survey"),
    "schedule": ("schedules.py", None, "choose bounded replay or tile capture"),
}
FORMAT = "rosalind.synthetic-walkthrough.v1"
EXPECTED = {
    "panel/decisions.tsv": "53833a48fbc3ed3a0df68fd301b041d6a8a027de97b1f31587b3363fd381679b",
    "revisit/decisions.tsv": "1f090a9a1c6201fe487c9af89e2088f7f1f416b357df36c9143e30972cb75d06",
}


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def invoke(tool, *args):
    return subprocess.run(
        [sys.executable, "-B", "-E", "-S", TOOLS / tool, *args],
        check=True,
        capture_output=True,
        text=True,
    ).stdout


def validate(folder):
    for name, expected in EXPECTED.items():
        if digest(folder / name) != expected:
            raise ValueError(
                f"{folder / name}: expected synthetic decisions changed. "
                "Restore the example and check the screening rules before interpreting results."
            )
    for name, expected in [
        ("panel/remeasure.bed", b"toy\t3\t4\n"),
        ("revisit/gaps.bed", b"toy\t3\t4\ntoy\t4\t5\n"),
    ]:
        if (folder / name).read_bytes() != expected:
            raise ValueError(f"{folder / name}: restore the missing measurements in the example")
    meta = json.loads((folder / "archive/manifest.json").read_bytes())
    sha = meta["archive_sha256"]
    invoke("review.py", "verify", folder / "archive", "--expect", sha)
    for subdir in ("panel", "revisit"):
        report = folder / subdir
        summary = json.loads((report / "summary.json").read_bytes())
        if (
            summary["archive_sha256"] != sha
            or summary["status"] != "partial"
            or summary["sample"] != "SYNTHETIC"
            or summary["policies_sha256"] != digest(folder / "policies.tsv")
            or (
                subdir == "revisit"
                and summary["candidates_sha256"] != digest(folder / "requests.tsv")
            )
        ):
            raise ValueError(f"{report}: inconsistent example, regenerate from a clean checkout")
        files = (
            ("decisions.tsv", "gaps.bed")
            if subdir == "revisit"
            else ("decisions.tsv", "report.html", "remeasure.bed")
        )
        if summary["outputs_sha256"] != {f: digest(report / f) for f in files}:
            raise ValueError(f"{report}: changed outputs, restore the original review files")
    return sha


def demo(destination):
    if destination.exists() or destination.is_symlink():
        raise ValueError(f"{destination} already exists. Keep that review and choose a new --out.")
    if not destination.parent.is_dir():
        raise ValueError(
            f"{destination.parent} does not exist. Choose an existing parent directory."
        )
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix=".second-look-") as tmp:
        folder = Path(tmp)
        saved = folder / "archive"
        policies = folder / "policies.tsv"
        requests = folder / "requests.tsv"
        shutil.copyfile(TOOLS / "demo.tsv", policies)
        shutil.copyfile(TOOLS / "requests.tsv", requests)
        invoke("review.py", "demo", "--out", saved)
        invoke("review.py", "compare", saved, "--policies", policies, "--out", folder / "panel")
        invoke(
            "revisit.py",
            saved,
            "--candidates",
            requests,
            "--policies",
            policies,
            "--out",
            folder / "revisit",
        )
        sha = validate(folder)
        outputs = {
            file.relative_to(folder).as_posix(): digest(file)
            for file in sorted(folder.rglob("*"))
            if file.is_file()
        }
        summary = dict(format=FORMAT, archive_sha256=sha, files_sha256=outputs)
        destination.mkdir(mode=0o700)
        for file in folder.iterdir():
            file.rename(destination / file.name)
        (destination / "example.json").write_text(
            json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
    print("Synthetic example verified. One candidate passes each of the first two rules.")
    print("Position 1 starts passing. Position 2 stops passing.")
    print("The partial result is intentional. Position 4 needs detail and 5 was never measured.")
    print(f"Open  {(destination / 'panel/report.html').resolve()}")
    print(f"Read  {destination / 'revisit/decisions.tsv'}")
    print(f"Archive SHA-256  {sha}")


def check(folder):
    marker = folder / "example.json"
    data = json.loads(marker.read_bytes())
    if data["format"] != FORMAT or not isinstance(data["files_sha256"], dict):
        raise ValueError(f"{marker}: unknown example, use a matching version of the launcher")
    actual = {
        "requests.tsv",
        "policies.tsv",
        "archive/manifest.json",
        "archive/evidence.jsonl.gz",
        "panel/decisions.tsv",
        "panel/summary.json",
        "panel/remeasure.bed",
        "panel/report.html",
        "revisit/decisions.tsv",
        "revisit/summary.json",
        "revisit/gaps.bed",
    }
    if set(data["files_sha256"]) != actual:
        raise ValueError(
            f"{marker}: incomplete inventory. Regenerate the example in a new directory."
        )
    for name in sorted(actual):
        if digest(folder / name) != data["files_sha256"][name]:
            raise ValueError(
                f"{folder / name}: changed since demo. Edit copies and keep originals."
            )
    if validate(folder) != data["archive_sha256"]:
        raise ValueError(f"{marker}: archive identity differs from this example")
    print("Checked 36 panel decisions and 18 ordered answers. Both gaps are preserved.")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        allow_abbrev=False,
        epilog="Start here: python3 scripts/second_look.py demo --out my-review",
    )
    if sys.version_info < (3, 11):
        parser.error("Use Python 3.11 or newer, for example python3.12 scripts/second_look.py demo")
    sub = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")
    start = sub.add_parser(
        "demo", help="generate a local report and a copy of the editable inputs", allow_abbrev=False
    )
    start.add_argument("--out", type=Path, default=Path("my-review"), help="new folder (my-review)")
    verify = sub.add_parser(
        "check", help="check the original walkthrough after copying or moving it"
    )
    verify.add_argument("folder", type=Path)
    for command, (_, _, help_text) in COMMANDS.items():
        sub.add_parser(command, help=help_text, add_help=False)
    try:
        if sys.argv[1:2] and sys.argv[1] in COMMANDS:
            tool, subcommand, _ = COMMANDS[sys.argv[1]]
            path = TOOLS / tool
            if not path.is_file():
                parser.error(f"missing {path}. Download the complete source preview.")
            cmd = [sys.executable, "-B", path, *([subcommand] if subcommand else []), *sys.argv[2:]]
            return subprocess.run(cmd).returncode
        args = parser.parse_args()
        if args.command == "demo":
            demo(args.out)
        else:
            check(args.folder)
    except subprocess.CalledProcessError as exc:
        parser.error(exc.stderr.strip() or "Example failed. Restore the source files and retry.")
    except (OSError, ValueError, TypeError, KeyError, RecursionError) as exc:
        parser.error(f"Cannot verify the synthetic example. {exc}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
