"""Check the random-index Selmer preprint, the rank law and the direct sums."""

import hashlib
import subprocess
import sys
import zipfile
from fractions import Fraction
from itertools import product
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1] / "fst-mathematics" / "bsd" / "selmer-walk"
CALC = PAPER / "Calculations"


def test_selmer_walk_release():
    fields = (PAPER / "SHA256.tsv").read_text(encoding="utf-8").splitlines()
    assert fields[0].split() == ["SHA256", "Bytes", "File"]
    paths = set()
    for line in fields[1:]:
        digest, size, name = line.split("\t")
        path = PAPER / name
        assert path.resolve().is_relative_to(PAPER) and name not in paths
        data = path.read_bytes()
        assert len(data) == int(size)
        assert hashlib.sha256(data).hexdigest() == digest
        paths.add(name)

    editions = {f"SelmerWalk_{lang}.{ext}" for lang in ("en", "ger") for ext in ("tex", "pdf")}
    with zipfile.ZipFile(PAPER / "Walk_checks.zip") as archive:
        assert archive.testzip() is None
        names = set(archive.namelist())
        assert len(names) == len(archive.infolist()) == 22
        assert all(Path(name).name == name for name in names)
        assert paths == {f"Calculations/{name}" for name in names} | editions | {"Walk_checks.zip"}
        for name in names:
            assert archive.read(name) == (CALC / name).read_bytes()
    for name in editions:
        if name.endswith(".pdf"):
            assert (PAPER / name).read_bytes().startswith(b"%PDF-")
        else:
            text = (PAPER / name).read_text(encoding="utf-8")
            assert "2724" in text and "8169" in text
            assert "4.290041411639" in text.replace("{,}", ".")
    subprocess.run([sys.executable, "-B", "Replay.py", "check"], cwd=CALC, check=True)


def test_selmer_walk_border_counts():
    """Exhaust all 4 by 4 alternating matrices, checking two visits and a first hit."""
    p = 5
    four = joint = delayed = fixed = 0
    for a, b, c, d, e, f in product(range(p), repeat=6):
        # The leading 2 by 2 corner is nonsingular iff a != 0.
        if (a * f - b * e + c * d) % p:
            four += 1
            if a:
                joint += 1
            else:
                delayed += 1
        if not a:
            fixed += 1

    # Start with one zero row. The rank can first hit zero at step 1 or 3.
    q = Fraction(1, p)
    assert Fraction(four, p**6) == (1 - q) * (1 - q**3)
    assert Fraction(joint, p**6) == (1 - q) ** 2
    assert Fraction(delayed, p**6) == q * (1 - q**2) * (1 - q)
    # Start with a zero 2 by 2 block. The earliest hit is now at step 2.
    assert Fraction(delayed, fixed) == (1 - q**2) * (1 - q)


def test_selmer_walk_direct_pairs():
    totals = (CALC / "ThreePairs.txt").read_text(encoding="utf-8").splitlines()[2:]
    stats = (CALC / "PrimeStats.txt").read_text(encoding="utf-8").splitlines()
    predicted = [line for line in stats if line.startswith("first partner of 251 with predicted")]
    assert len(predicted) == len(totals) == 3
    for depth, item, line in zip((0, 2, 3), predicted, totals, strict=True):
        q, r, value, error, raw = map(int, line.split())
        assert q == 251 and error == 0
        assert (2 * value - raw) % 125 == 0
        prefix, coords = item.split(" (")
        assert int(prefix.split()[-1]) == depth
        partner, u, v, det = map(int, coords.rstrip(")").split(", "))
        assert r == partner and (65 * v - u) % 125 == det
        for a in range(1, 4):
            assert (value % (5**a) == 0) == (det**2 % (5**a) == 0) == (depth >= a)
