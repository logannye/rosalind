"""Run the frozen development comparison in REPEAT_CHECK.md on the pinned local fixture."""

import argparse
import io
import json
import os
import platform
import runpy
import statistics
import subprocess
import sys
import tempfile
from itertools import groupby
from pathlib import Path
from time import perf_counter_ns as clock

import archive
import audit
import capture
import revisit
import schedules
import screening
from archive import check

HERE = Path(__file__).resolve().parent
ARMS = ("selective", "full_joint", "fixed", "parquet", "fresh")


def requests(sites):
    return [
        revisit.Request(c, int(p), ref, alt)
        for c, p, ref in sites
        for alt in archive.BASES
        if alt != ref
    ]


def workload(sites, rules):
    return [
        (requests(sites[start::step]), rules[:2] + (rules[-1:] if start == 2 else []))
        for start, step in [(0, 100), (1, 10), (2, 10)]
    ]


def decisions(rows, queries, rules):
    return [
        [*q.fields(), name, answer]
        for q in queries
        for name, _, answer, *_ in revisit.decisions(q, rows[q.key], rules)
    ]


def fresh(tsv, bam, queries, rules):
    source = capture.named_source(Path(str(tsv) + ".manifest.json"), None)
    answers = []
    with capture.open_bam(bam, source) as opened:
        for _, group in groupby(queries, key=lambda q: q.key):
            batch = list(group)
            joint = capture.joint_at(opened, source, batch[0])
            for q in batch:
                for rule in rules:
                    depth = forward = reverse = 0
                    for (base, rev, bq, mq), n in joint.items():
                        if bq >= rule.bq and mq >= rule.mapq:
                            depth += n
                            if base == q.alt:
                                if rev:
                                    reverse += n
                                else:
                                    forward += n
                    answers.append(
                        [*q.fields(), rule.name, rule.screen.classify(depth, forward, reverse)]
                    )
    return answers


def prepare(arm, tsv, bam, saved, rules):
    if arm == "fresh":
        return None
    if arm in ("selective", "full_joint"):
        k = "1" if arm == "selective" else "0"
        args = schedules.parser().parse_args(
            [str(tsv), "--bam", str(bam), "--retain-alt", k, "--out", str(saved)]
        )
        return schedules.pack(args)["archive_sha256"]
    # Both alternative stores consume the capture stream before gzip or archive sealing.
    buf = io.StringIO()
    meta = capture.write(
        tsv, Path(str(tsv) + ".manifest.json"), None, bam, 1, buf, schedule=schedules.Schedule()
    )
    meta["retain_alt"] = 1
    buf.seek(0)
    rows = [archive.parse_site(line, meta, None) for line in buf]
    if arm == "fixed":
        table = {}
        for row in rows:
            table[str(row.pos)] = {
                alt: [
                    d[2]
                    for d in revisit.decisions(
                        revisit.Request(row.contig, row.pos, row.ref, alt), row, rules
                    )
                ]
                for alt in row.alts
            }
        saved.write_bytes(json.dumps(table, separators=(",", ":")).encode())
    else:
        import pyarrow as pa
        import pyarrow.parquet as pq

        table = pa.table(
            dict(
                contig=[r.contig for r in rows],
                pos=[r.pos for r in rows],
                ref=[r.ref for r in rows],
                counts=[r.counts for r in rows],
                bq=[list(r.bq.items()) for r in rows],
                mapq=[list(r.mapq.items()) for r in rows],
                cells=[
                    json.dumps(r.cells, separators=(",", ":")) if r.cells else None for r in rows
                ],
            )
        )
        pq.write_table(table, saved, compression="zstd", row_group_size=512)
    return archive.digest(saved)


def query(arm, tsv, bam, saved, key, queries, rules):
    if arm == "fresh" or (arm == "fixed" and len(rules) > 2):
        return fresh(tsv, bam, queries, rules), 1
    if arm == "fixed":
        check(archive.digest(saved) == key, "fixed table changed")
        table = json.loads(saved.read_bytes())
        return [
            [*q.fields(), rule.name, answer]
            for q in queries
            for rule, answer in zip(rules, table[str(q.pos)][q.alt], strict=True)
        ], 0
    if arm == "parquet":
        import pyarrow.parquet as pq

        check(archive.digest(saved) == key, "Parquet changed")
        table = pq.read_table(
            saved, filters=[("pos", "in", sorted({q.pos for q in queries}))], use_threads=False
        )
        rows = {
            (c, p): archive.Site(
                c, p, ref, counts, dict(bq), dict(mq), json.loads(detail) if detail else None
            )
            for c, p, ref, counts, bq, mq, detail in zip(*table.to_pydict().values(), strict=True)
        }
        check(
            len(rows) == len(queries) // 3 and all(rows[q.key].ref == q.ref for q in queries),
            "Parquet identity mismatch",
        )
    else:
        rows = revisit.inventory(saved, archive.manifest(saved, key), queries, {})
    return decisions(rows, queries, rules), 0


def measure(arm, tsv, bam, lists):
    with tempfile.TemporaryDirectory() as tmp:
        saved = Path(tmp) / "store"
        start = clock()
        key = prepare(arm, tsv, bam, saved, lists[0][1])
        prep = clock() - start
        stored = sum(f.stat().st_size for f in Path(tmp).rglob("*") if f.is_file())
        results = []
        for queries, rules in lists:
            start = clock()
            rows, opens = query(arm, tsv, bam, saved, key, queries, rules)
            elapsed = clock() - start
            results.append(dict(ns=elapsed, bam_opens=opens, answers=rows))
        return dict(
            arm=arm,
            prepare_ns=prep,
            prepare_bam_opens=int(arm != "fresh"),
            stored_bytes=stored,
            requests=results,
            total_ns=prep + sum(r["ns"] for r in results),
        )


def reference(tsv, bam, lists):
    oracle = runpy.run_path(str(audit.ORACLE))
    source = capture.named_source(Path(str(tsv) + ".manifest.json"), None)
    with capture.open_bam(bam, source) as opened:
        return [
            [
                [*q.fields(), rule.name, state]
                for q in queries
                for rule, (state, _) in zip(
                    rules, audit.direct(opened, q, rules, oracle, False), strict=True
                )
            ]
            for queries, rules in lists
        ]


def adjudicate(result, expected):
    for i, (response, truth) in enumerate(zip(result["requests"], expected, strict=True), 1):
        rows = response.pop("answers")
        check(len(rows) == len(truth), f"{result['arm']} list {i}: denominator changed")
        for j, (row, target) in enumerate(zip(rows, truth, strict=True), 1):
            check(
                row == target and row[-1] in ("pass", "fail"),
                f"{result['arm']} list {i} row {j}: {row}, expected {target}",
            )
        response.update(
            correct=len(rows),
            passed=sum(r[-1] == "pass" for r in rows),
            ordered_sha256=archive.identity(rows),
        )


def main():
    import pyarrow as pa
    import pyarrow.parquet
    import pyarrow.dataset
    import validate_panel as panel

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path)
    group.add_argument("--worker", choices=ARMS, help=argparse.SUPPRESS)
    args = parser.parse_args()
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    tsv, bam = args.root / panel.TSV, args.root / panel.BAM
    pins = panel.sources()
    panel.CHECKS["check_inputs"](args.root)
    panel.policies()
    with tsv.open() as f:
        next(f)
        sites = [line.split("\t")[:3] for line in f]
    check(
        len(sites) == 10000
        and len({r[0] for r in sites}) == 1
        and len({r[1] for r in sites}) == 10000,
        "restore the pinned single-contig fixture",
    )
    lists = workload(sites, screening.policies(panel.POLICIES, 20, 20)[0])
    if args.worker:
        print(json.dumps(measure(args.worker, tsv, bam, lists)))
        return
    check(not args.out.exists(), "choose an unused output filename")
    expected = reference(tsv, bam, lists)
    results = []
    for rotation in range(3):
        for arm in ARMS[rotation:] + ARMS[:rotation]:
            run = subprocess.run(
                [sys.executable, "-B", __file__, str(args.root), "--worker", arm],
                stdout=subprocess.PIPE,
                timeout=120,
                check=True,
                env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"),
            )
            result = json.loads(run.stdout)
            adjudicate(result, expected)
            result["rotation"] = rotation + 1
            results.append(result)
            print(rotation + 1, arm, result["total_ns"] / 1e9, flush=True)
    panel.CHECKS["check_inputs"](args.root)
    check(panel.sources() == pins, "source changed during comparison, repeat all rotations")
    medians = {
        arm: statistics.median(r["total_ns"] for r in results if r["arm"] == arm) for arm in ARMS
    }
    report = dict(
        format="rosalind.repeat.dev.v1",
        platform=platform.platform(),
        python=platform.python_version(),
        pyarrow=pa.__version__,
        pysam=panel.pysam.__version__,
        blake3=panel.blake3.__version__,
        sources=pins,
        results=results,
        median_total_ns=medians,
        selective_advances=4 * medians["selective"]
        <= 3 * min(medians[a] for a in ARMS if a != "selective"),
    )
    with args.out.open("x") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
