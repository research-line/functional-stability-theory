"""Offline release and boundary checks for two trace kernels over the rationals."""

import csv
import hashlib
import re
import zipfile
from fractions import Fraction
from math import isqrt
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1] / "fst-mathematics/bsd/second-layer"
CODE = PACKAGE / "Calculations"


def test_release_hashes_and_archive():
    members = {
        "Bit.py", "Calibrate.py", "Compare.py", "Dyadic.py", "Exact.py",
        "First.json", "LIESMICH.md", "Local.py", "Manin2724.txt", "Measure.cpp",
        "Moment.cpp", "Moment.py", "Output.txt", "README.md", "SHA256SUMS",
        "Second.cpp", "Symbols.py", "Totals.py", "Units.py", "Vector.json", "Verify.py",
    }
    wanted = {"Calculations/" + name for name in members} | {
        "SecondLayer_" + lang + "." + ext
        for lang in ("en", "ger") for ext in ("pdf", "tex")
    } | {"SecondLayer_checks.zip"}
    with (PACKAGE / "SHA256.tsv").open(encoding="utf-8", newline="") as stream:
        table = list(csv.DictReader(stream, delimiter="\t"))
    assert {row["File"] for row in table} == wanted
    assert len(table) == len(wanted)
    for row in table:
        data = (PACKAGE / row["File"]).read_bytes()
        assert len(data) == int(row["Bytes"])
        assert hashlib.sha256(data).hexdigest() == row["SHA256"]
    with zipfile.ZipFile(PACKAGE / "SecondLayer_checks.zip") as archive:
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


Q = 2318249
TRACE = -496407


def _reduce_quadratic(coefficients):
    """Horner evaluation modulo Q and Z² − TRACE Z + 1 in ascending order."""
    x = y = 0
    for v in reversed(coefficients):
        x, y = (v - y) % Q, (x + TRACE * y) % Q
    return x, y


def _row(label):
    output = (CODE / "Output.txt").read_text(encoding="utf-8").splitlines()
    line, = [row for row in output if re.fullmatch(label + r"(?: -?\d+){25}", row)]
    return [int(x) for x in line.split()[1:]]


def test_manuscripts_and_scope():
    en, de = [
        (PACKAGE / ("SecondLayer_" + lang + ".tex")).read_text(encoding="utf-8")
        for lang in ("en", "ger")
    ]
    assert "no assertion of a general solution" in en
    assert "keinen allgemeinen Lösungsanspruch" in de
    assert "The absolute strong formula for the original rank-two curve" in en
    assert "Die absolute starke Formel für die Ausgangskurve vom Rang zwei" in de
    formulas = []
    for source in (en, de):
        assert len(re.findall(r"^\\markpage\{", source, re.M)) == 61
        assert "https://doi.org/10.5281/zenodo.25278390" in source
        assert r"D_{\chi^{-1}}(\lambda)=L_{q,\alpha}(g)(\kappa\lambda)" in source
        assert len(re.findall(r"^\\report\{\[", source, re.M)) == 15
        blocks = re.findall(r"\\\[(.*?)\\\]", source, re.S)
        assert len(blocks) >= 95
        formulas.append([
            " ".join(x.replace("ungerade Primzahlen", "odd primes").split())
            for x in blocks
        ])
    assert formulas[0] == formulas[1]


def test_two_factors_and_new_prime():
    assert all(Q % j for j in range(2, isqrt(Q) + 1))
    # Frobenius acts by inversion on the primitive 25th roots.
    assert Q % 125 == 124
    assert pow(TRACE**2 - 4, (Q - 1) // 2, Q) == Q - 1
    assert _reduce_quadratic([1] + [0] * 24 + [-1]) == (0, 0)
    assert _reduce_quadratic([1] + [0] * 4 + [-1]) != (0, 0)
    assert (5 * Q)**2 == 134356960650025
    assert (25 * Q)**2 == 3358924016250625


def test_reduced_masses():
    assert _reduce_quadratic(_row("U")) == (0, 0)
    a = _reduce_quadratic(_row("T0"))
    b = _reduce_quadratic(_row("T1"))
    assert a == (19935, 1191154)
    assert b == (1067444, 170306)
    assert tuple((v - u) % Q for u, v in zip(a, b)) == (1047509, 1297401)


def test_nonzero_first_moment():
    row = _row("linear")
    h = _reduce_quadratic(row)
    assert h == (927091, 2304902)
    a, b = [v * pow(-1126, -2, Q) % Q for v in h]
    assert (a, b) == (776041, 1313038)
    assert (a * a + TRACE * a * b + b * b) % Q == 2124284
    for lang in ("en", "ger"):
        tex = (PACKAGE / ("SecondLayer_" + lang + ".tex")).read_text(encoding="utf-8")
        for start in range(0, 25, 5):
            assert "&".join(map(str, row[start:start + 5])) in tex


def test_finite_difference_on_conductors():
    # The affine part must disappear for each fixed triple, before the limit.
    t = [Fraction(1, (Q - 1) * Q**j) for j in range(7)]
    for lam in (-7, 0, 1, 2, 20):
        v = [lam * a + Fraction(23 - 13 * j, 4) for j, a in enumerate(t)]
        for j in range(len(t) - 2):
            assert v[j] - 2*v[j + 1] + v[j + 2] == lam * (1 - Fraction(1, Q))**2 * t[j]
