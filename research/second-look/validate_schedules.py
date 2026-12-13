"""Run the fixed HG002 capture comparison from SCHEDULES.md on local pinned files."""

import argparse
import hashlib
import json
import platform
import statistics
import subprocess
import sys
import tempfile
import time
import zlib
from pathlib import Path

import blake3
import pysam

import archive
import schedules
from screening import SIBLING
from validate_hg002 import BAM, COLD, PINS, check_inputs

HERE = Path(__file__).resolve().parent
CLI = HERE / "schedules.py"
# Independent direct-CIGAR panel validation, arms 0 and 1, retained payloads.
ORACLE = {
    0: "3cbc3f90ed463d98ca3ba3e23383b37aa6a92f9f422c23e83b553591420ff03d",
    1: "9bf4aaf91620bc8dbf5363d1547350be43281381c810c4705c91ebe659eac6b7",
}


def code():
    return {
        path.name: archive.digest(path)
        for base, modules in (
            (HERE, "capture screening archive review schedules validate_schedules"),
            (SIBLING, "validate_hg002 bounds observations provenance remeasure"),
        )
        for name in modules.split()
        for path in (base / f"{name}.py",)
    }


def run(root, out, k, mode, refuse=False):
    command = [
        sys.executable,
        "-B",
        CLI,
        root / COLD,
        "--bam",
        root / BAM,
        "--out",
        out,
        "--retain-alt",
        str(k),
        "--schedule",
        mode,
        "--tile-loci",
        "256",
        "--max-cells",
        "1" if refuse else "16384",
        "--max-fetches",
        "1000000",
    ]
    start = time.perf_counter_ns()
    done = subprocess.run(command, capture_output=True, text=True, timeout=90)
    wall = time.perf_counter_ns() - start
    if refuse:
        if done.returncode != 2 or "--max-cells" not in done.stderr or out.exists():
            raise ValueError("one cell must be rejected without publishing an archive")
        return {
            "mode": mode,
            "k": k,
            "exit": 2,
            "wall_ns": wall,
            "max_cells": 1,
            "published": False,
        }
    if done.returncode:
        raise ValueError(f"{mode} K={k} failed after {wall} ns. {done.stderr}")
    data = json.loads(done.stdout)
    payload = out / archive.PAYLOAD
    manifest = out / "manifest.json"
    if hashlib.sha256(payload.read_bytes()).hexdigest() != ORACLE[k]:
        raise ValueError(f"{mode} K={k} differs from the CIGAR-checked panel payload")
    if (
        data["loci"] != 10_000
        or data["detailed_loci"] != (82 if k else 10000)
        or data["peak_cells"] > data["peak_reserved"]
        or data["peak_reserved"] > 16384
        or data["peak_loci"] > 256
        or data["fetches"] != data["tiles"] + data["replays"]
    ):
        raise ValueError("incorrect population or exceeded resource reservation")
    file_bytes = payload.stat().st_size + manifest.stat().st_size
    return dict(
        data,
        wall_ns=wall,
        k=k,
        payload_sha256=ORACLE[k],
        manifest_sha256=archive.digest(manifest),
        staged_archive_bytes=file_bytes,
    )


def validate(root):
    sources = code()
    check_inputs(root)
    sizes = {
        p: (root / p).stat().st_size for p in (COLD, COLD + ".manifest.json", BAM, BAM + ".bai")
    }
    runs = []
    with tempfile.TemporaryDirectory() as temp:
        scratch = Path(temp)
        modes = schedules.MODES
        refusals = [run(root, scratch / "refused", 0, m, refuse=True) for m in modes]
        for i in range(3):
            for k in (0, 1):
                for mode in modes[i:] + modes[:i]:
                    sample = run(root, scratch / str(len(runs)), k, mode)
                    if any(
                        r["k"] == k and r["manifest_sha256"] != sample["manifest_sha256"]
                        for r in runs
                    ):
                        raise ValueError(f"{mode} K={k} produced a different manifest")
                    runs.append(sample)
                    print(f"{len(runs)}/18 verified K={k} {mode}", file=sys.stderr, flush=True)
    check_inputs(root)
    if sources != code():
        raise ValueError("capture source changed during the run, repeat on a stable tree")
    medians = {
        k: {
            mode: statistics.median(r["wall_ns"] for r in runs if r["k"] == k and r["mode"] == mode)
            for mode in modes
        }
        for k in ORACLE
    }
    return {
        "artifact": "second-look.schedules.development.v1",
        "system": platform.platform(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "pysam": pysam.__version__,
        "blake3": blake3.__version__,
        "zlib": zlib.ZLIB_RUNTIME_VERSION,
        "code_sha256": sources,
        "input_sha256": {name: PINS[name] for name in sizes},
        "file_bytes": sizes,
        "logical_full_read_bytes_per_capture": sum(sizes.values())
        + sizes[BAM]
        + sizes[BAM + ".bai"],
        "scope": [
            "One local warm HG002 capture per process, no descendants. Timings include launch and publication.",
            "Logical input total covers full passes only. Additional indexed BAM and index traffic unmeasured.",
            "OS process disk charges include unrelated startup reads. Cache hits may contribute zero.",
            "Peak RSS sampled as process high-water at final telemetry. No hard process memory limit.",
            "Staging counts regular file lengths, excluding filesystem overhead. No extra capture spill.",
            "Validation measures sealing and archive verification only. Source validation included in total.",
            "No fresh extraction or downstream review timed. Development data only.",
        ],
        "expected_refusals": refusals,
        "median_wall_ns": medians,
        "dense_trigger": 5 * medians[0]["auto"] <= 4 * medians[0]["replay"],
        "sparse_trigger": 10 * medians[1]["auto"] <= 11 * medians[1]["replay"],
        "runs": runs,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path, help="local 2026-09-18 validation directory")
    p.add_argument("--out", type=Path, required=True, help="new aggregate JSON file")
    args = p.parse_args()
    if args.out.exists():
        p.error("choose a fresh --out path")
    result = validate(args.root.resolve())
    with args.out.open("x") as dest:
        json.dump(result, dest, sort_keys=True, indent=2)
        dest.write("\n")
