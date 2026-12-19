"""Consistency checks for the two texts and the reproducibility package."""

import csv
import hashlib
import re
import unittest
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
CALC = ROOT / "Calculations"


def equations(lang):
    text = (ROOT / f"Edge_{lang}.tex").read_text(encoding="utf-8")
    blocks = re.findall(
        r"\\begin\{(equation\*?|align\*?|gather\*?)\}(.*?)\\end\{\1\}", text, re.S
    )
    return [(kind, "".join(body.split())) for kind, body in blocks]


class TestEdge(unittest.TestCase):
    def test_hashes(self):
        with (ROOT / "SHA256.tsv").open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len({row["File"] for row in rows}), 16)
        for row in rows:
            path = (ROOT / row["File"]).resolve()
            self.assertTrue(path.is_relative_to(ROOT))
            data = path.read_bytes()
            self.assertEqual(len(data), int(row["Bytes"]))
            self.assertEqual(hashlib.sha256(data).hexdigest(), row["SHA256"])

    def test_zip(self):
        entries = (CALC / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        sums = {name: digest for digest, name in (s.split("  ", 1) for s in entries)}
        self.assertEqual(len(sums), 10)
        with ZipFile(ROOT / "Edge_checks.zip") as archive:
            self.assertEqual(len(archive.namelist()), 11)
            self.assertEqual(set(archive.namelist()), set(sums) | {"SHA256SUMS"})
            for name in archive.namelist():
                path = (CALC / name).resolve()
                self.assertTrue(path.is_relative_to(CALC))
                self.assertEqual(archive.read(name), path.read_bytes())
                if name in sums:
                    self.assertEqual(hashlib.sha256(archive.read(name)).hexdigest(), sums[name])

    def test_equations(self):
        en = equations("en")
        self.assertEqual(len(en), 30)
        self.assertEqual(en, equations("ger"))

    def test_detours(self):
        # Each of two directions has one vertex per pair 0 <= i < j <= d.
        # Moving either endpoint by one gives one undirected edge per legal move.
        detours = flips = 0
        for d in range(2, 17):
            pairs = {(i, j) for j in range(1, d + 1) for i in range(j)}
            detours += 2 * len(pairs)
            flips += 2 * sum(
                (i + a, j + b) in pairs for i, j in pairs for a, b in ((1, 0), (0, 1))
            )
        self.assertEqual((detours, flips), (1630, 2720))
        report = (CALC / "Airy.txt").read_text(encoding="utf-8")
        self.assertTrue(report.splitlines()[0].endswith(f": {detours} {flips}"))


if __name__ == "__main__":
    unittest.main()
