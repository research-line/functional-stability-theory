"""Small independent checks on the CM lattice preprint and its reproducible supplement."""

import hashlib
import json
import subprocess
import sys
import zipfile
from itertools import pairwise
from math import gcd, prod
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1] / "fst-mathematics" / "hodge" / "cm-lattices"
CODE = PAPER / "Calculations"


def test_release_bytes_and_archive():
    lines = (PAPER / "SHA256.tsv").read_text(encoding="utf-8").splitlines()
    assert len(lines) == 23
    paths = set()
    for line in lines[1:]:
        digest, n, name = line.split("\t")
        path = PAPER / name
        assert path.resolve().is_relative_to(PAPER) and name not in paths
        data = path.read_bytes()
        assert len(data) == int(n)
        assert hashlib.sha256(data).hexdigest() == digest
        paths.add(name)

    with zipfile.ZipFile(PAPER / "CM_checks.zip") as archive:
        assert archive.testzip() is None
        files = {f for f in paths if f.startswith("Calculations/")}
        assert len(files) == len(archive.namelist()) == 17
        assert set(archive.namelist()) == files
        for name in files:
            assert archive.read(name) == (PAPER / name).read_bytes()
    for language in ("en", "ger"):
        prefix = f"HodgeLattices_v01_{language}"
        assert (PAPER / (prefix + ".pdf")).read_bytes().startswith(b"%PDF-")
        assert "CM\\_checks.zip" in (PAPER / (prefix + ".tex")).read_text(encoding="utf-8")
    subprocess.run([sys.executable, "-B", "Replay.py", "check"], cwd=CODE, check=True)


def test_cm_surface_factors_and_counts():
    controls = json.loads((CODE / "control.json").read_bytes())
    assert len(controls["principal"]) == 98
    assert len(controls["ideals"]) == 20
    surfaces = 0
    for profiles in controls.values():
        for row in profiles:
            if len(row["f"]) != 2:
                continue
            d = abs(row["D"])
            a, b = row["f"]
            g = gcd(a, b)
            eps = 2 if d * g % 2 == 0 else 1
            pair = [eps * a * b // (g * g), d * a * b // eps]
            assert list(map(int, row["smith"])) == pair
            assert prod(pair) == d * (a * b // g) ** 2 and pair[1] % pair[0] == 0
            surfaces += 1
    assert surfaces > 20

    report = json.loads((CODE / "AmbientLattices.json").read_bytes())
    factors = report["smith"]
    assert report["controls"] == 118 and len(factors) == 70
    assert all(b % a == 0 for a, b in pairwise(factors))
    assert factors[-1] == 1_382_400_000
    assert prod(factors) == 2**504 * 3**170 * 5**193
    calls = json.loads((CODE / "ConductorTests.json").read_bytes())["counts"]
    assert calls["exact"] + calls["corrected"] == calls["profiles"] == 3076
    assert calls["boundary"] == 193
