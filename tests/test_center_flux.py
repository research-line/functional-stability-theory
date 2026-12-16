"""Audit the released Wilson center-flux package with standard Python."""

import csv
import hashlib
import re
import zipfile
from fractions import Fraction
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1] / "fst-physics/yang-mills/center-flux"
CHECKS = PACKAGE / "Calculations"


def test_release_bytes():
    with (PACKAGE / "SHA256.tsv").open(encoding="utf-8", newline="") as stream:
        entries = list(csv.DictReader(stream, delimiter="\t"))
    files = {entry["File"] for entry in entries}
    members = {"Verify.py", "SHA256SUMS", "README.md", "LIESMICH.md"}
    names = ("Gram", "Axes", "Layers", "Corners", "Quaternions")
    members.update(name + suffix for name in names for suffix in (".py", ".txt"))
    paper = {f"CenterFlux_{lang}.{ext}" for lang in ("en", "ger") for ext in ("pdf", "tex")}
    assert len(entries) == len(files) == 19
    assert files == paper | {"CenterFlux_checks.zip"} | {"Calculations/" + name for name in members}
    for entry in entries:
        path = (PACKAGE / entry["File"]).resolve()
        assert PACKAGE in path.parents
        data = path.read_bytes()
        assert len(data) == int(entry["Bytes"])
        assert hashlib.sha256(data).hexdigest() == entry["SHA256"]
    archive = PACKAGE / "CenterFlux_checks.zip"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
        "bb71b7782e618c8a1fe2acdfb8556d1f5d1dceaba27d3a0c9b96f5a09ff86346"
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


def test_transverse_gram_ratio():
    # On a product of two two-point paths the only coexact mode has nu=4.
    # The short circle has length four. Compute 2 cosh(4 arcosh(3)) by recurrence.
    previous, current = 2, 6
    for _ in range(3):
        previous, current = current, 6 * current - previous
    ratio = Fraction(current + 2, current - 2)
    assert ratio == Fraction(289, 288)
    gram = (CHECKS / "Gram.txt").read_text(encoding="utf-8").splitlines()
    assert gram[0].endswith(f"ratio {ratio}")
    assert gram[-1] == "exact matches 50 of 50"


def test_reported_domains():
    axes = (CHECKS / "Axes.txt").read_text(encoding="utf-8")
    totals = re.findall(r"pairs (\d+) wrong/omitted (\d+) wrong/temporal (\d+)", axes)
    assert [sum(map(int, column)) for column in zip(*totals)] == [36, 24, 12]
    faces = (CHECKS / "Quaternions.txt").read_text(encoding="utf-8").splitlines()
    assert sum(int(row.split()[-1]) for row in faces) == 3096
    layers = (CHECKS / "Layers.txt").read_text(encoding="utf-8")
    assert re.findall(r"colors 2 labelings (\d+)", layers) == [str(2**16)]
    assert sum(map(int, re.findall(r"colors 3 labelings (\d+)", layers))) == 1500
    corners = (CHECKS / "Corners.txt").read_text(encoding="utf-8")
    assert sum(map(int, re.findall(r"structured (\d+)", corners))) == 116
    # Colors, sites, endpoint times. Six of these inputs recur in another series.
    assert list(map(int, re.findall(r"majority certificate (\d+)", corners))) == [2 * 4 * 2] * 3


def test_endpoint_assumptions():
    # Spatial half-tori have equal endpoints and no majority. The two
    # boundaries consist of four horizontal disagreement edges each.
    width, time = 132, 4
    first = tuple(int(x < width // 2) for x in range(width))
    rows = (first,) * time
    walls = sum(row[x] != row[x - 1] for row in rows for x in range(width))
    assert 16 * walls < width
    assert rows[0] == rows[time // 2]
    assert 2 * sum(rows[0]) == width
    assert time < width
    # Interchanging space and time puts all disagreements on temporal
    # edges. Two full walls separate the endpoints and violate the size bound.
    layers = tuple((int(2 * t < time),) * width for t in range(time))
    assert not any(row[x] != row[x - 1] for row in layers for x in range(width))
    assert sum(a != b for a, b in zip(layers[0], layers[time // 2])) == width
    boundaries = [sum(a != b for a, b in zip(row, layers[t - 1])) for t, row in enumerate(layers)]
    assert sorted(boundaries) == [0, 0, width, width]
