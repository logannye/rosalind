"""Independent finite oracle for the per-allele marginal model."""

import itertools
import unittest
from collections import defaultdict
from fractions import Fraction

from bounds import Screen, evaluate


class BoundsTest(unittest.TestCase):
    def test_all_assignments_through_depth_six(self):
        # Permutation of whole observations changes neither margins nor outcomes.
        states = list(itertools.product("FRO", (0, 1), (0, 1)))
        answers = defaultdict(set)
        examined = 0
        for n in range(7):
            for reads in itertools.combinations_with_replacement(states, n):
                examined += 1
                alleles = [a for a, b, m in reads]
                retained = [a for a, b, m in reads if b and m]
                bq = sum(b for a, b, m in reads)
                mq = sum(m for a, b, m in reads)
                key = n, alleles.count("F"), alleles.count("R"), bq, mq
                answers[key].add((len(retained), retained.count("F"), retained.count("R")))
        self.assertEqual(examined, 18564)
        self.assertEqual(len(answers), sum((n + 1) ** 3 * (n + 2) // 2 for n in range(7)))
        screens = [
            Screen(*params)
            for params in itertools.product(
                (1, 3), (1, 2, 4), (0, 1, 2), map(Fraction, ("0", "1/3", "1/2", "1"))
            )
        ]
        any_subset = defaultdict(bool)
        for key, outcomes in answers.items():
            depths = [d for d, f, r in outcomes]
            counts = [f + r for d, f, r in outcomes]
            for screen in screens:
                actual = evaluate(*key, screen)
                gates = {
                    d >= screen.depth
                    and f + r >= screen.alt
                    and f >= screen.strand
                    and r >= screen.strand
                    and Fraction(f + r, d) >= screen.fraction
                    for d, f, r in outcomes
                }
                expected = "unresolved" if len(gates) > 1 else ("pass" if True in gates else "fail")
                any_subset[key[:3], screen] |= True in gates
                self.assertEqual(
                    (
                        actual.depth_min,
                        actual.depth_max,
                        actual.alt_min,
                        actual.alt_max,
                        actual.decision,
                    ),
                    (min(depths), max(depths), min(counts), max(counts), expected),
                    (key, screen, outcomes),
                )
        for (margins, screen), possible in any_subset.items():
            self.assertEqual(
                screen.possible_without_histograms(*margins), possible, (margins, screen)
            )

    def test_joint_collision(self):
        # Two ALT reads, same marginal totals. Aligned quality flags give one survivor,
        # crossed flags give none. No marginal-only method can choose between them.
        result = evaluate(2, 2, 0, 1, 1, Screen(1, 1, 0, Fraction(1)))
        self.assertEqual((result.alt_min, result.alt_max, result.decision), (0, 1, "unresolved"))

    def test_exact_fraction_at_large_depth(self):
        n = 2**64 - 1
        screen = Screen(1, 1, 0, Fraction(1, 3))
        for count, decision in [(n // 3 - 1, "fail"), (n // 3, "pass"), (n // 3 + 1, "pass")]:
            self.assertEqual(evaluate(n, count, 0, n, n, screen).decision, decision)

    def test_fraction_and_depth_must_hold_at_the_same_depth(self):
        # No solution reaches depth 4 and 60% ALT, though either alone is feasible.
        self.assertEqual(evaluate(6, 1, 1, 4, 4, Screen(4, 1, 0, Fraction("0.6"))).decision, "fail")
