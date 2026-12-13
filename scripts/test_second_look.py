"""Run the documented public entry points in fresh directories without site packages."""

import csv
import json
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from onboarding import snippet

ROOT = Path(__file__).resolve().parents[1]
PYTHON = [sys.executable, "-B", "-E", "-S"]
TOOL = ROOT / "scripts/second_look.py"
START = [
    ["python3", "scripts/second_look.py", "demo", "--out", "my-review"],
    ["python3", "scripts/second_look.py", "check", "my-review"],
]


def check_start(path, text):
    message = (
        f"START001 {path} smoke:second-look: a first run must create and verify the same "
        "directory without installation. Restore the two commands "
        + " then ".join(shlex.join(row) for row in START)
        + ". Recheck with python3 -m unittest discover -s scripts -p test_second_look.py"
    )
    try:
        commands = [shlex.split(line) for line in snippet(text, "second-look", "sh").splitlines()]
    except ValueError as error:
        raise ValueError(message) from error
    if commands != START:
        raise ValueError(message)
    return commands


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class StarterTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory(prefix="review with spaces ")
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)

    def cli(self, *args, expected=0):
        run = subprocess.run([*PYTHON, TOOL, *args], cwd=self.work, capture_output=True, text=True)
        self.assertEqual(run.returncode, expected, run.stderr)
        self.assertNotIn("Traceback", run.stderr)
        return run

    def test_readme_and_guide(self):
        for name in ("README.md", "docs/start-here.md"):
            steps = check_start(name, (ROOT / name).read_text(encoding="utf-8"))
        for step in steps:
            self.cli(*step[2:])
        folder = self.work / "my-review"
        panel = table(folder / "panel/decisions.tsv")
        self.assertEqual(len(panel), 36)
        self.assertEqual(
            [
                (r["pos"], r["alt"], r["transition"], r["alt_count"], r["depth"])
                for r in panel
                if r["policy"] == "higher_quality" and r["transition"] in ("gained", "lost")
            ],
            [("1", "C", "gained", "2", "2"), ("2", "C", "lost", "0", "2")],
        )
        review = table(folder / "revisit/decisions.tsv")
        self.assertEqual(
            [int(r["request"]) for r in review], [i for i in range(1, 7) for _ in range(3)]
        )
        self.assertEqual(
            [(r["measurement"], r["depth"], r["decision"]) for r in review[8:15:3]],
            [
                ("zero_depth", "0", "fail"),
                ("measured", ".", "unresolved"),
                ("unmeasured", ".", "unresolved"),
            ],
        )
        self.assertEqual([dict(r, request="6") for r in review[:3]], review[-3:])
        moved = folder.rename(self.work / "new home")
        self.cli("check", moved)

    def test_quickstart_diagnostic(self):
        text = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertEqual(check_start("README.md", text + "\n"), START)
        for change in (
            text.replace("check my-review", "check other"),
            text.replace("smoke:second-look", "marker"),
        ):
            with self.assertRaisesRegex(
                ValueError, r"START001 README.md smoke:second-look: .*Recheck"
            ):
                check_start("README.md", change)

    def test_edit_and_strict_partial(self):
        self.cli("demo")
        folder = self.work / "my-review"
        self.cli(
            "compare",
            folder / "archive",
            "--policies",
            folder / "policies.tsv",
            "--require-complete",
            "--out",
            "strict",
            expected=3,
        )
        self.assertEqual((self.work / "strict/remeasure.bed").read_bytes(), b"toy\t3\t4\n")
        lines = snippet(
            (ROOT / "docs/start-here.md").read_text(encoding="utf-8"), "two-rules", "sh"
        ).splitlines()
        self.assertEqual(lines[0], "head -n 3 my-review/policies.tsv > two-rules.tsv")
        (self.work / "two-rules.tsv").write_bytes(
            b"".join((folder / "policies.tsv").read_bytes().splitlines(keepends=True)[:3])
        )
        self.assertEqual(len(lines), 2)
        args = shlex.split(lines[1])
        self.assertEqual(args[:3], START[0][:2] + ["compare"])
        self.cli(*args[2:])
        result = self.work / "revised-review"
        self.assertEqual(len(table(result / "decisions.tsv")), 24)
        self.assertEqual(json.loads((result / "summary.json").read_bytes())["status"], "complete")
        self.cli("check", folder)

    def test_preserve_existing_and_reject_edits(self):
        self.cli("demo")
        path = self.work / "my-review/revisit/decisions.tsv"
        path.write_bytes(b"changed")
        self.assertIn("choose a new", self.cli("demo", expected=2).stderr)
        self.assertEqual(path.read_bytes(), b"changed")
        self.assertIn("decisions.tsv", self.cli("check", "my-review", expected=2).stderr)

    def test_notebook_matches_every_recorded_output(self):
        doc = json.loads((ROOT / "examples/second-look.ipynb").read_bytes())
        cells = [cell for cell in doc["cells"] if cell["cell_type"] == "code"]
        self.assertGreaterEqual(len(cells), 4)
        program = "\n".join("".join(cell["source"]) for cell in cells)
        expected = "".join("".join(output["text"]) for cell in cells for output in cell["outputs"])
        for cwd in [ROOT, ROOT / "examples"]:
            run = subprocess.run([*PYTHON, "-c", program], cwd=cwd, capture_output=True, text=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertEqual(run.stdout, expected)
            self.assertIn("higher_quality pass 0 unresolved 0", run.stdout)

    def test_commands(self):
        usage = self.cli("--help").stdout
        for command in (
            "plan",
            "pack",
            "verify",
            "compare",
            "revisit",
            "cohort",
            "audit",
            "trial",
            "impact",
            "sky",
            "schedule",
        ):
            self.assertIn(command, usage)
            self.assertIn("usage:", self.cli(command, "--help").stdout)


if __name__ == "__main__":
    unittest.main()
