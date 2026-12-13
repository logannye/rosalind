"""Check the static illustration against the offline demo with unittest discover -s web/learn."""

import csv
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAGE = ROOT / "web/index.html"
REPO = "https://github.com/logannye/rosalind"
PREVIEW = "codex/scientist-preview"


def read_rows(path):
    with path.open(encoding="utf-8") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def counts(row):
    if row["depth"] == ".":
        return "Unknown", ""
    if row["depth"] == "0":
        return "0 depth", ""
    support = int(row["alt_count"])
    bases = "C" * support + "A" * (int(row["depth"]) - support)
    return f"{support} of {row['depth']}", bases


class Page(unittest.TestCase):
    def setUp(self):
        doctype, body = PAGE.read_text(encoding="utf-8").split("\n", 1)
        self.assertEqual(doctype.lower(), "<!doctype html>")
        self.page = ET.fromstring(body)

    def test_offline_and_destinations(self):
        policy = self.page.find(".//meta[@http-equiv='Content-Security-Policy']")
        self.assertIn("default-src 'none'", policy.get("content").split(";"))
        for tag in ("script", "link", "form", "iframe", "img"):
            self.assertIsNone(self.page.find(f".//{tag}"), f"{PAGE}: keep the demo self-contained")
        links = {a.get("href") for a in self.page.iter("a")}
        self.assertIn("./verify/", links)
        self.assertTrue((PAGE.parent / "verify/index.html").is_file())
        for href in links:
            with self.subTest(href=href):
                if href in {REPO, REPO + "/releases", f"{REPO}/tree/{PREVIEW}", "./verify/"}:
                    continue
                if href.startswith("#"):
                    self.assertIsNotNone(self.page.find(f".//*[@id='{href[1:]}']"))
                    continue
                self.assertTrue(href.startswith(REPO + "/"), f"{PAGE}: use a repository link")
                kind, target = href[len(REPO) + 1 :].split("/", 1)
                self.assertIn(kind, {"tree", "blob"})
                ref = PREVIEW if target.startswith(PREVIEW) else "main"
                self.assertTrue(target.startswith(ref + "/"))
                path = ROOT / target[len(ref) + 1 :].split("#")[0]
                self.assertTrue(
                    path.is_file() if kind == "blob" else path.is_dir(),
                    f"{PAGE}: restore {path} or repair its link and rerun unittest discover -s web/learn",
                )

    def test_displayed_decisions(self):
        command = self.page.find(".//code[@id='command']")
        args = ["scripts/second_look.py", "demo", "--out"]
        self.assertEqual("".join(command.itertext()), " ".join(["python3", *args, "my-review"]))
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "my-review"
            subprocess.run(
                [sys.executable, "-B", *args, out], cwd=ROOT, check=True, stdout=subprocess.PIPE
            )
            self.assertTrue((out / "panel/report.html").is_file())
            rows = read_rows(out / "panel/decisions.tsv")
            revisit = read_rows(out / "revisit/decisions.tsv")
        self.assertEqual(len(rows), 36)
        self.assertEqual(
            [(r["measurement"], r["decision"]) for r in revisit if r["pos"] == "5"],
            [("unmeasured", "unresolved")] * 3,
        )
        self.assertTrue(all(r["decision"] == "fail" for r in rows if r["alt"] != "C"))
        controls = [control.get("id") for control in self.page.findall(".//input[@type='radio']")]
        self.assertEqual(controls, ["higher_quality", "one_read"])
        table = self.page.findall(".//tbody/tr")
        self.assertEqual([tr.findtext("th") for tr in table], list("1234"))
        for policy in ("original", *controls):
            panel = [r for r in rows if r["policy"] == policy]
            stats = Counter(r["decision"] for r in panel)
            expected = (
                f"{stats['pass']} pass, {stats['fail']} fail, {stats['unresolved']} unresolved"
            )
            total = self.page.find(f".//p[@class='result'][@data-policy='{policy}']/span")
            self.assertEqual(total.tail.strip(), expected, f"{PAGE}: update {policy} totals")
            for tr in table:
                pos = tr.findtext("th")
                row = next(r for r in panel if r["pos"] == pos and r["alt"] == "C")
                before, after, outcome = tr.findall("td")
                cell = before if policy == "original" else after
                glyphs = "".join(node.text for node in cell.findall("span/*"))
                with self.subTest(policy=policy, site=pos):
                    self.assertEqual(
                        (cell.text, glyphs), counts(row), f"{PAGE}: match C counts to decisions.tsv"
                    )
                    if policy == "original":
                        continue
                    label = outcome.findtext(f"span[@data-policy='{policy}']")
                    label = label or "".join(outcome.itertext()).lstrip("↑↓ ")
                    expected = {"stable_fail": "Still fails"}.get(
                        row["transition"], row["transition"].capitalize()
                    )
                    self.assertEqual(label, expected, f"{PAGE}: correct transition at site {pos}")
