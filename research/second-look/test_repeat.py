"""Protect the three request sets and the independent decision accounting."""

import json
import unittest
from pathlib import Path

import validate_repeat as repeat


class RepeatTests(unittest.TestCase):
    def test_workload(self):
        sites = [("toy", i + 1, "A") for i in range(10000)]
        lists = repeat.workload(sites, list(range(5)))
        self.assertEqual([len(q) * len(r) for q, r in lists], [600, 6000, 9000])
        self.assertEqual([q[0].pos for q, r in lists], [1, 2, 3])
        self.assertEqual([q[-1].pos for q, r in lists], [9901, 9992, 9993])
        self.assertEqual([r for q, r in lists], [[0, 1], [0, 1], [0, 1, 4]])

    def test_wrong_identity_and_missing_answer(self):
        a = ["toy", 1, "A", "C", "original", "pass"]
        b = ["toy", 2, "A", "C", "original", "fail"]

        def evaluate(rows):
            result = dict(arm="test", requests=[dict(answers=rows)])
            repeat.adjudicate(result, [[a, b]])
            return result["requests"][0]

        self.assertEqual(evaluate([a, b])["correct"], 2)
        for rows in ([b, a], [a], [a, b[:-1] + ["unresolved"]]):
            with self.assertRaisesRegex(ValueError, "list 1"):
                evaluate(rows)

    def test_recorded_comparison(self):
        first = self.check_record("hg002-repeat.json")
        replay = self.check_record("hg002-repeat-replay.json")
        self.assertEqual(first, replay)

    def check_record(self, name):
        saved = json.loads(Path(__file__).with_name(name).read_bytes())
        runs = saved["results"]
        self.assertEqual(len(runs), 15)
        self.assertEqual(
            {(r["rotation"], r["arm"]) for r in runs},
            {(i, a) for a in repeat.ARMS for i in (1, 2, 3)},
        )
        for r in runs:
            self.assertEqual([q["correct"] for q in r["requests"]], [600, 6000, 9000])
            self.assertEqual(r["total_ns"], r["prepare_ns"] + sum(q["ns"] for q in r["requests"]))
            self.assertEqual(
                [q["ordered_sha256"] for q in r["requests"]],
                [q["ordered_sha256"] for q in runs[0]["requests"]],
            )
        totals = {a: sorted(r["total_ns"] for r in runs if r["arm"] == a)[1] for a in repeat.ARMS}
        self.assertEqual(saved["median_total_ns"], totals)
        target = totals.pop("selective")
        self.assertEqual(saved["selective_advances"], 4 * target <= 3 * min(totals.values()))
        return [(row["ordered_sha256"], row["passed"]) for row in runs[0]["requests"]]
