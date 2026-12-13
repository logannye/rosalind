"""Decisions over all local assignments consistent with the chosen margins."""

from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class Screen:
    depth: int
    alt: int
    strand: int
    fraction: Fraction

    def __post_init__(self):
        if self.depth < 1 or self.alt < 1 or self.strand < 0 or not 0 <= self.fraction <= 1:
            raise ValueError("require depth and ALT >= 1, strand >= 0 and fraction in [0,1]")

    def enough(self, count, depth):
        return count * self.fraction.denominator >= depth * self.fraction.numerator

    def possible_without_histograms(self, depth, forward, reverse):
        """Under tightening the empty subset fails. Can any subset pass?"""
        count = forward + reverse
        return (
            depth >= self.depth
            and count >= self.alt
            and min(forward, reverse) >= self.strand
            and self.enough(count, max(count, self.depth))
        )

    def classify(self, depth, forward, reverse):
        count = forward + reverse
        if (
            depth >= self.depth
            and count >= self.alt
            and min(forward, reverse) >= self.strand
            and self.enough(count, depth)
        ):
            return "pass"
        return "fail"


@dataclass(frozen=True)
class Bounds:
    depth_min: int
    depth_max: int
    alt_min: int
    alt_max: int
    decision: str


def evaluate(n, forward, reverse, bq_pass, mapq_pass, screen):
    """n and both quality totals refer only to originally callable reads."""
    alt = forward + reverse
    if min(forward, reverse, bq_pass, mapq_pass) < 0 or max(alt, bq_pass, mapq_pass) > n:
        raise ValueError("allele/strand or quality counts outside callable population")
    low = max(0, bq_pass + mapq_pass - n)
    high = min(bq_pass, mapq_pass)
    losses = n - low
    least_alt = max(0, alt - losses)
    most_alt = min(alt, high)
    # The worst possible ALT fraction occurs at the smallest surviving depth.
    if (
        low >= screen.depth
        and least_alt >= screen.alt
        and max(0, min(forward, reverse) - losses) >= screen.strand
        and screen.enough(least_alt, low)
    ):
        decision = "pass"
    else:
        # At this depth retain ALT first, reserving the required strands.
        # Beyond this point the best possible fraction can only decrease.
        d = max(low, screen.depth, screen.alt, 2 * screen.strand)
        possible = (
            d <= high
            and alt >= screen.alt
            and min(forward, reverse) >= screen.strand
            and screen.enough(min(alt, d), d)
        )
        decision = "unresolved" if possible else "fail"
    return Bounds(low, high, least_alt, most_alt, decision)
