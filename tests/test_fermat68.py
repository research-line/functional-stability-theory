"""Audit the released Fermat degree 68 package with standard Python."""

import csv
import hashlib
import re
import zipfile
from math import gcd, prod
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1] / "fst-mathematics/hodge/fermat-68"
CHECKS = PACKAGE / "Calculations"


def test_release_bytes():
    with (PACKAGE / "SHA256.tsv").open(encoding="utf-8", newline="") as stream:
        entries = list(csv.DictReader(stream, delimiter="\t"))
    files = {entry["File"] for entry in entries}
    members = {"Verify.py", "SHA256SUMS", "README.md", "LIESMICH.md"}
    names = ("Verify68", "Maps68", "Family68")
    members.update(name + suffix for name in names for suffix in (".py", ".txt"))
    paper = {f"Fermat68_{lang}.{ext}" for lang in ("en", "ger") for ext in ("pdf", "tex")}
    assert len(entries) == len(files) == 15
    assert files == paper | {"Fermat68_checks.zip"} | {"Calculations/" + name for name in members}
    for entry in entries:
        path = (PACKAGE / entry["File"]).resolve()
        assert PACKAGE in path.parents
        data = path.read_bytes()
        assert len(data) == int(entry["Bytes"])
        assert hashlib.sha256(data).hexdigest() == entry["SHA256"]
    archive = PACKAGE / "Fermat68_checks.zip"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
        "573bc4845715bba9060007bc74d84c0ecc801a7388fc59820277827363d4bcf0"
    )
    with zipfile.ZipFile(archive) as z:
        assert len(z.namelist()) == len(members)
        assert set(z.namelist()) == members
        for name in members:
            assert z.read(name) == (CHECKS / name).read_bytes()
    checksums = (CHECKS / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    assert len(checksums) == len(members) - 1
    assert set(checksums) == {
        f"{hashlib.sha256((CHECKS / name).read_bytes()).hexdigest()}  {name}"
        for name in members - {"SHA256SUMS"}
    }


def test_six_character_orbit():
    a = (1, 5, 62, 7, 13, 48, 34, 41, 61)
    b = (1, 10, 57, 13, 21, 34, 29, 47, 60)
    b9 = tuple(9 * x % 68 for x in b)
    w = a + b9
    for i in range(0, 18, 3):
        triple = w[i:i + 3]
        assert sum(triple) % 68 == 0 and gcd(68, *triple) == 1
    units = [u for u in range(68) if gcd(68, u) == 1]
    orbit = {tuple(x * u % 68 for x in w) for u in units}
    assert len(orbit) == 32
    assert {sum(t) for t in orbit} == {9 * 68}
    assert {sum(t[:9]) for t in orbit} == {4 * 68, 5 * 68}
    assert all(t.count(34) == 2 for t in orbit)
    log = (CHECKS / "Verify68.txt").read_text(encoding="utf-8")
    assert f"witness {w}" in log
    for lang in ("en", "ger"):
        tex = (PACKAGE / f"Fermat68_{lang}.tex").read_text(encoding="utf-8")
        for t in (a, b, b9):
            label = r"\mid ".join(",".join(map(str, t[i:i+3])) for i in range(0, 9, 3))
            assert label in tex


def test_incidence_tables_in_both_manuscripts():
    a = (1, 5, 62, 7, 13, 48, 34, 41, 61)
    b = (1, 10, 57, 13, 21, 34, 29, 47, 60)
    pattern = r"(\d+)&\\texttt\{(\d{3} \d{3} \d{3})\}&(\d+)&(\d+)"
    for lang in ("en", "ger"):
        tex = (PACKAGE / f"Fermat68_{lang}.tex").read_text(encoding="utf-8")
        rows = re.findall(pattern, tex)
        assert len(rows) == 20
        for side, weights in enumerate((a, b)):
            degree = [0] * 9
            num = credit = 0
            for count, triple, residue, amount in rows[side::2]:
                v = [int(x) for x in triple if x != " "]
                h = sum(x*y for x, y in zip(v, weights)) % 68
                assert h == int(residue)
                assert int(amount) == int(count) * gcd(68, h)
                num += int(count)
                credit += int(amount)
                degree = [x + int(count)*y for x, y in zip(degree, v)]
            assert degree[::3] == degree[1::3] == degree[2::3]
            assert num == 75
            assert credit == 3064
            assert sum(degree[::3]) * 68 - credit == -4
            assert 2 - 2*951 == 2*68 - num*68 + credit


def test_derivative_matrices_and_whole_archive():
    logs = (CHECKS / "Family68.txt").read_text(encoding="utf-8").splitlines()
    for i, wanted in enumerate((10819, 47282)):
        entries = [int(x) for x in re.findall(r"\d+", logs[i])]
        assert len(entries) == 10
        assert entries[1] == entries[2] == entries[5] == 0
        assert prod(entries[:9:4]) % 65537 == entries[-1] == wanted
    for f in ("Family68", "Maps68", "Verify68"):
        assert (CHECKS / (f+".txt")).read_text(encoding="utf-8").endswith("PASS\n")
