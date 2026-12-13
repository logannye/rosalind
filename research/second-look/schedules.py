"""Capture one Second Look archive with bounded BAM revisits or contiguous tiles."""

import argparse
import gzip
import io
import json
import os
import sys
import time
import zlib
from collections import Counter
from pathlib import Path

import archive
import review
import screening

HERE = Path(__file__).resolve().parent
MODES = ("replay", "tile", "auto")
AUTO_MIN = 8


class Schedule:
    """One capture. Bounds apply to active joint counters and indexed fetches."""

    def __init__(self, mode="auto", tile_loci=256, max_cells=16384, max_fetches=1_000_000):
        archive.check(mode in MODES, "use replay, tile or auto")
        for value, name in (
            (tile_loci, "--tile-loci"),
            (max_cells, "--max-cells"),
            (max_fetches, "--max-fetches"),
        ):
            archive.check(type(value) is int and value > 0, f"{name} must be positive")
        self.mode = mode
        self.tile_loci = tile_loci
        self.max_cells = max_cells
        self.max_fetches = max_fetches
        self.fetches = self.tiles = self.replays = self.read_visits = 0
        self.query_bases_visited = self.peak_loci = self.peak_cells = self.peak_reserved = 0
        self._available = self._used = 0

    def stats(self):
        return {k: v for k, v in vars(self).items() if not k.startswith("_")}

    def visit(self, read):
        self.read_visits += 1
        self.query_bases_visited += read.query_length

    def new_cell(self):
        if self._used >= self._available:
            raise ValueError("BAM exceeds the TSV joint cell reservation. Check original inputs.")
        self._used += 1
        self.peak_cells = max(self.peak_cells, self._used)

    def _reserve(self, rows, slots):
        if self.fetches >= self.max_fetches:
            raise ValueError(
                f"{rows[0].contig}:{rows[0].pos}: --max-fetches {self.max_fetches} exhausted. "
                "Increase it or allow larger tiles."
            )
        self._available, self._used = slots, 0
        self.fetches += 1
        self.peak_loci = max(self.peak_loci, len(rows))
        self.peak_reserved = max(self.peak_reserved, slots)

    def _flush(self, rows, slots, opened, source):
        import capture

        if not rows:
            return
        # If the fetch budget cannot cover a replay of all loci, conserve fetches
        # even on short adjacent runs. Singletons always use the simpler path.
        scarce = self.max_fetches < source.loci
        if self.mode == "replay" or (
            self.mode == "auto" and (len(rows) == 1 or (not scarce and len(rows) < AUTO_MIN))
        ):
            for row in rows:
                self._reserve([row], capacity(row))
                self.replays += 1
                yield row, capture.confirmed(row, capture.joint_at(opened, source, row, meter=self))
            return

        self._reserve(rows, slots)
        self.tiles += 1
        joints = [Counter() for _ in rows]
        first = rows[0].pos - 1
        for read in capture.eligible_reads(opened, source, rows[0], rows[-1].pos, self):
            for q, pos in enumerate(read.get_reference_positions(full_length=True)):
                if pos is None or not first <= pos < first + len(rows):
                    continue
                i = pos - first
                key = capture.cell(read, q, rows[i].ref, source.bq)
                if key is not None:
                    if key not in joints[i]:
                        self.new_cell()
                    joints[i][key] += 1
        for row, joint in zip(rows, joints, strict=True):
            yield row, capture.confirmed(row, joint)

    def run(self, rows, opened, source):
        """Split on every gap so no extra locus changes filter or error semantics."""
        batch, slots = [], 0
        width = 1 if self.mode == "replay" else self.tile_loci
        for row, selected in rows:
            cost = capacity(row) if selected else 0
            if cost > self.max_cells:
                raise ValueError(
                    f"{row.contig}:{row.pos}: need {cost} joint cells. "
                    f"Increase --max-cells from {self.max_cells} to at least {cost}."
                )
            if batch and (
                not selected
                or row.contig != batch[-1].contig
                or row.pos != batch[-1].pos + 1
                or len(batch) == width
                or slots + cost > self.max_cells
            ):
                yield from self._flush(batch, slots, opened, source)
                batch, slots = [], 0
            if selected:
                batch.append(row)
                slots += cost
            else:
                yield row, None
        yield from self._flush(batch, slots, opened, source)


def capacity(row):
    """Every populated joint cell needs one observation and one bin on each axis."""
    strands = sum(n > 0 for pair in row.strands.values() for n in pair)
    return min(row.depth, strands * len(row.bq) * len(row.mapq))


def parser():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("evidence", type=Path, help="named-sample Rosalind evidence TSV")
    p.add_argument("--receipt", type=Path, help="default EVIDENCE.manifest.json")
    p.add_argument("--descriptor", type=Path, help="original descriptor for dataset extract")
    p.add_argument("--bam", type=Path, required=True, help="original BAM with adjacent .bam.bai")
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--retain-alt",
        type=review.parse_threshold,
        metavar="K",
        help="0 for all detail, none for summaries",
    )
    group.add_argument(
        "--for-policies", type=Path, help="capture unresolved positions for these rules"
    )
    p.add_argument(
        "--schedule",
        choices=MODES,
        default="auto",
        help="auto tiles runs of at least eight positions, or two under a tight fetch budget",
    )
    p.add_argument(
        "--tile-loci", type=int, default=256, help="max adjacent positions per batch (256)"
    )
    p.add_argument(
        "--max-cells",
        type=int,
        default=16384,
        help="active joint keys (16384), not a process RAM cap",
    )
    p.add_argument(
        "--max-fetches", type=int, default=1_000_000, help="maximum indexed BAM fetches (1000000)"
    )
    p.add_argument(
        "--out", type=Path, required=True, help="new archive directory, parent must exist"
    )
    return p


def pack(args):
    import capture

    plan = Schedule(args.schedule, args.tile_loci, args.max_cells, args.max_fetches)
    target = screening.policy_data(args.for_policies).decode() if args.for_policies else None
    with review.stage(args.out, "manifest.json") as root:
        with (
            (root / archive.PAYLOAD).open("xb") as raw,
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as zipped,
            io.TextIOWrapper(zipped, encoding="utf-8", newline="\n") as out,
        ):
            meta = capture.write(
                args.evidence,
                review.receipt(args),
                args.descriptor,
                args.bam,
                args.retain_alt,
                out,
                target,
                schedule=plan,
            )
        if target is not None:
            meta["target_policies"] = target
        meta.update(
            format=archive.FORMAT,
            retain_alt=args.retain_alt,
            producer=review.code_identity(
                *(
                    HERE / f"{name}.py"
                    for name in ("review", "capture", "archive", "screening", "schedules")
                ),
                *(
                    screening.SIBLING / f"{name}.py"
                    for name in ("observations", "provenance", "remeasure", "bounds")
                ),
            ),
        )
        start = time.perf_counter_ns()
        review.seal(root, meta)
        validation_ns = time.perf_counter_ns() - start
    return dict(
        plan.stats(),
        archive_sha256=meta["archive_sha256"],
        validation_ns=validation_ns,
        loci=meta["loci"],
        detailed_loci=meta["detailed_loci"],
    )


def process_disk_reads():
    """OS charge to this process. Cached reads may contribute zero."""
    if sys.platform == "linux":
        with Path("/proc/self/io").open() as stream:
            return int(dict(line.split(": ") for line in stream)["read_bytes"])
    if sys.platform == "darwin":
        import ctypes

        # macOS sys/resource.h, struct rusage_info_v2. The final pair follows
        # ri_uuid and 16 uint64_t counters. libproc borrows the buffer synchronously.
        class Usage(ctypes.Structure):
            _fields_ = [
                ("uuid", ctypes.c_ubyte * 16),
                ("prior", ctypes.c_uint64 * 16),
                ("read_bytes", ctypes.c_uint64),
                ("written_bytes", ctypes.c_uint64),
            ]

        usage = Usage()
        query = ctypes.CDLL("/usr/lib/libproc.dylib").proc_pid_rusage
        query.argtypes = (ctypes.c_int, ctypes.c_int, ctypes.POINTER(Usage))
        query.restype = ctypes.c_int
        if query(os.getpid(), 2, ctypes.byref(usage)) == 0:
            return usage.read_bytes
    return None


def main():
    p = parser()
    try:
        result = pack(p.parse_args())
    except (
        ValueError,
        OSError,
        KeyError,
        TypeError,
        IndexError,
        EOFError,
        OverflowError,
        RecursionError,
        zlib.error,
        ModuleNotFoundError,
    ) as exc:
        p.error(f"capture failed. {exc}")
    try:
        result["process_disk_read_bytes"] = process_disk_reads()
    except (OSError, AttributeError, KeyError, ValueError):
        result["process_disk_read_bytes"] = None
    if sys.platform in ("darwin", "linux"):
        import resource

        result["peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
            1 if sys.platform == "darwin" else 1024
        )
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
