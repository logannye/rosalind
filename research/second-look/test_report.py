"""Read back report tables independently of the HTML generator."""

import unittest
from html.parser import HTMLParser

from report import render


class Review(HTMLParser):
    def __init__(self, html):
        super().__init__()
        self.tables = {}
        self.links = set()
        self.tags = set()
        self.cell = None
        self.feed(html)
        self.close()

    def handle_starttag(self, tag, attrs):
        self.tags.add(tag)
        attrs = dict(attrs)
        if tag == "a":
            self.links.add(attrs["href"])
        if tag == "table":
            self.rows = self.tables[attrs["aria-label"]] = []
        if tag == "tr":
            self.rows.append([])
        if tag in ("th", "td"):
            self.cell = ""

    def handle_data(self, text):
        if self.cell is not None:
            self.cell += text

    def handle_endtag(self, tag):
        if tag in ("th", "td"):
            self.rows[-1].append(self.cell)
            self.cell = None


def fixture():
    first = {
        "name": "original",
        "bq": 20,
        "mapq": 20,
        "min_depth": 10,
        "min_alt": 2,
        "min_strand": 1,
        "min_fraction": "1/50",
        "pass": 1,
        "fail": 29999,
        "unresolved": 0,
        "stable_pass": 1,
        "stable_fail": 29999,
        "gained": 0,
        "lost": 0,
        "exact": 30000,
    }
    second = {
        **first,
        "name": "stricter",
        "bq": 30,
        "mapq": 40,
        "pass": 0,
        "unresolved": 1,
        "stable_pass": 0,
        "stable_fail": 29998,
        "lost": 1,
        "exact": 6,
    }
    return {
        "sample": "HG002",
        "loci": 10000,
        "detailed_loci": 2,
        "retain_alt": 3,
        "archive_sha256": "a" * 64,
        "policies": [first, second],
        "zero_depth_loci": 12,
        "remeasure_loci": 1,
    }


class ReportTests(unittest.TestCase):
    def test_decisions_and_exact_counts_are_separate(self):
        html = render(fixture(), [])
        page = Review(html)
        self.assertEqual(
            page.tables["Screen outcomes"],
            [
                ["Policy", "Pass", "Unresolved", "Fail", "Exact counts"],
                ["original", "1", "0", "29,999", "30,000"],
                ["stricter", "0", "1", "29,999", "6"],
            ],
        )
        self.assertEqual(
            page.tables["Changes from baseline"][2], ["stricter", "0", "1", "0", "29,998", "1"]
        )
        self.assertEqual(
            page.tables["Inclusive screening thresholds"][2],
            ["stricter", "30", "40", "10", "2", "1", "1/50"],
        )
        self.assertEqual(html.count('style="width:100.000000%"'), 2)
        self.assertIn("12 of 10,000 measured loci had zero callable depth", html)
        self.assertIn("Unmeasured loci", html)
        self.assertNotIn("Examples to review", page.tables)

    def test_offline_text_cannot_add_script_or_links(self):
        attack = '</title><script>0</script><a href="https://example.invalid">A&B</a>'
        summary = fixture()
        summary["sample"] = summary["policies"][0]["name"] = attack
        row = dict(
            contig=attack,
            pos="42",
            ref="A",
            alt="C",
            policy="stricter",
            transition="unresolved",
            decision="unresolved",
            basis="bounds",
            depth=".",
            alt_count=".",
            forward=".",
            reverse=".",
        )
        html = render(summary, [row])
        page = Review(html)
        self.assertEqual(page.links, {"decisions.tsv", "remeasure.bed", "summary.json"})
        self.assertFalse(page.tags & {"script", "iframe", "img", "link", "base"})
        self.assertNotIn(attack, html)
        self.assertEqual(page.tables["Screen outcomes"][1][0], attack)
        self.assertEqual(
            page.tables["Examples to review"][1],
            [
                f"{attack}:42 A>C",
                "stricter",
                "unresolved",
                "unresolved",
                "bounds",
                ".",
                ".",
                ".",
                ".",
            ],
        )

    def test_no_hits_and_no_unresolved_rows(self):
        summary = fixture()
        first = summary["policies"][0]
        first.update({"pass": 0, "fail": 30000, "stable_pass": 0, "stable_fail": 30000})
        summary.update(policies=[first], retain_alt=None, detailed_loci=0, remeasure_loci=0)
        html = render(summary, [])
        self.assertIn("only summary counts and histograms", html)
        self.assertEqual(html.count('style="width:0.000000%"'), 2)
        self.assertEqual(
            Review(html).tables["Screen outcomes"][1], ["original", "0", "0", "30,000", "30,000"]
        )
