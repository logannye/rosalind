"""Build a synthetic report via the public CLIs, then check the example analyzer."""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOOL = HERE.parents[1] / "research" / "second-look"
PYTHON = [sys.executable, "-B", "-E", "-S"]


def prepare(work):
    archive, report = work / "archive", work / "report"
    subprocess.run(
        [*PYTHON, TOOL / "review.py", "demo", "--out", archive],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    pin = json.loads((archive / "manifest.json").read_bytes())["archive_sha256"]
    inputs = [
        "--candidates",
        TOOL / "requests.tsv",
        "--policies",
        TOOL / "demo.tsv",
        "--expect",
        pin,
    ]
    subprocess.run(
        [*PYTHON, TOOL / "revisit.py", archive, *inputs, "--out", report],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    return [*PYTHON, HERE / "analyze.py", report, *inputs]


def main():
    with tempfile.TemporaryDirectory() as scratch:
        result = subprocess.check_output(prepare(Path(scratch)))
    if result.decode().splitlines() != (HERE / "expected.tsv").read_text().splitlines():
        raise SystemExit("Example output changed. Compare the calculation with expected.tsv.")
    sys.stdout.buffer.write(result)


if __name__ == "__main__":
    main()
