"""Offline release and boundary checks for the magnetic Wilson sector."""

import csv
import hashlib
import re
import zipfile
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1] / "fst-physics/yang-mills/neutral-modes"
CODE = PACKAGE / "Calculations"


def test_release_hashes_and_archive():
    members = {
        "Clipping.py", "Clusters.py", "Cycle.py", "Detour.py", "Fock.py",
        "LIESMICH.md", "Measurements.py", "Output.txt", "README.md",
        "SHA256SUMS", "Twist.py", "Verify.py",
    }
    wanted = {"Calculations/" + name for name in members} | {
        "NeutralModes_" + lang + "." + ext
        for lang in ("en", "ger") for ext in ("pdf", "tex")
    } | {"NeutralModes_checks.zip"}
    with (PACKAGE / "SHA256.tsv").open(encoding="utf-8", newline="") as stream:
        table = list(csv.DictReader(stream, delimiter="\t"))
    assert {row["File"] for row in table} == wanted
    assert len(table) == len(wanted)
    for row in table:
        data = (PACKAGE / row["File"]).read_bytes()
        assert len(data) == int(row["Bytes"])
        assert hashlib.sha256(data).hexdigest() == row["SHA256"]
    with zipfile.ZipFile(PACKAGE / "NeutralModes_checks.zip") as archive:
        assert set(archive.namelist()) == members
        assert len(archive.namelist()) == len(members)
        assert archive.testzip() is None
        for name in members:
            assert archive.read(name) == (CODE / name).read_bytes()
    checks = (CODE / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    assert len(checks) == len(members) - 1
    assert sorted(checks) == sorted(
        hashlib.sha256((CODE / name).read_bytes()).hexdigest() + "  " + name
        for name in members - {"SHA256SUMS"}
    )


def test_manuscripts_scope_and_equations():
    languages = [
        (PACKAGE / ("NeutralModes_" + lang + ".tex")).read_text(encoding="utf-8")
        for lang in ("en", "ger")
    ]
    assert "continuum mass gap remains open" in languages[0]
    assert "Masselücke im Kontinuum bleibt offen" in languages[1]
    assert "no local neutral signal on a single copy" in languages[0]
    assert "auf einer einzelnen Kopie" in languages[1]
    formulas = []
    for source in languages:
        assert len(re.findall(r"^\\markpage\{", source, re.M)) == 37
        assert re.findall(r"\\report\{\[(\d+)\]", source) == [str(i) for i in range(1, 17)]
        assert "https://doi.org/10.5281/zenodo.25267381" in source
        assert "https://creativecommons.org/licenses/by/4.0/" in source
        numbered = re.findall(r"\\begin\{equation\}(.*?)\\end\{equation\}", source, re.S)
        displays = re.findall(r"\\\[(.*?)\\\]", source, re.S)
        assert len(numbered) == 15
        assert len(displays) == 47
        formulas.append([" ".join(x.split()) for x in numbered + displays])
    assert formulas[0] == formulas[1]


def test_half_period_forces_odd_sign():
    for m in (4, 8, 12):
        h = m // 2
        for tail in product((-1, 1), repeat=m - 1):
            x = (1,) + tail
            cover = x + tuple(-v for v in x)
            pair = [x[i] * cover[i + h] for i in range(m)]
            assert all(pair[i] == -pair[(i + h) % m] for i in range(m))
            assert sum(pair) == 0


def test_remainder_and_nonprimitive_twist():
    # The shift condition is equality after h steps. A one-site shift differs.
    def enumerate_fields(b, z):
        h = 8 // b
        invariant = unit_shift = 0
        for suffix in product(range(b), repeat=7):
            x = (0,) + suffix
            wrap = x + tuple((v + z) % b for v in x)
            a = tuple((wrap[i + h] - x[i]) % b for i in range(8))
            invariant += a == a[h:] + a[:h]
            unit_shift += len(set(a)) == 1
        return invariant, unit_shift

    assert enumerate_fields(4, 0) == (64, 16)
    assert enumerate_fields(4, 2) == (0, 0)
    assert enumerate_fields(3, 1)[0] == 3
    lines = (CODE / "Output.txt").read_text(encoding="utf-8").splitlines()
    minima = [
        int(row.split()[-1]) for row in lines
        if row.startswith("circle,alphabet,twist")
    ]
    assert minima == [8, 12, 0, 8, 8, 0, 0]


def test_clipping_and_length_cutoff():
    def clip(n, t):
        delta = Fraction(1, 8 * 2 ** ((n + 1) // 2))
        return min(1, max(0, (t - delta) / (1 - 2 * delta)))

    assert clip(1, Fraction(1, 2)) == Fraction(1, 2)
    for j in (*range(1, 257), 10000, 10**12):
        n = ((64 * (j + 1)) ** 2 - 1).bit_length()
        x = Fraction(2 * (j + 1), 2**n)
        assert clip(n, x) == 0
        assert clip(n, 1 - x) == 1


def test_shortest_phase_representatives():
    for m in range(4, 113, 4):
        for q in range(1, m // 2):
            order = m // gcd(m, q)
            a = [j if 2 * j <= order else j - order for j in range(1, order)]
            modes = [(x * q) % m for x in a]
            assert len(set(modes)) == order - 1 and 0 not in modes
            assert modes == [(j * q) % m for j in range(1, order)]
            assert all(abs(x) <= order // 2 for x in a)
