"""Check the Selmer preprint archive and try every sign at precision 25."""

import hashlib
import subprocess
import sys
import zipfile
from collections import Counter
from itertools import combinations, product
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1] / "fst-mathematics" / "bsd" / "one-degree"
CALC = PAPER / "Calculations"


def test_one_degree_manifest():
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

    editions = {f"OneDegree_{lang}.{ext}" for lang in ("en", "ger") for ext in ("tex", "pdf")}
    with zipfile.ZipFile(PAPER / "Degree_checks.zip") as archive:
        assert archive.testzip() is None
        files = set(archive.namelist())
        assert len(files) == len(archive.infolist()) == 28
        assert files == {f for f in paths if f.startswith("Calculations/")}
        assert paths == files | editions | {"Degree_checks.zip"}
        for name in files:
            assert archive.read(name) == (PAPER / name).read_bytes()
    for name in editions:
        if name.endswith(".pdf"):
            assert (PAPER / name).read_bytes().startswith(b"%PDF-")
        else:
            assert "1246" in (PAPER / name).read_text(encoding="utf-8")
    subprocess.run([sys.executable, "-B", "Replay.py", "check"], cwd=CALC, check=True)


def quartets(conductor):
    """Enumerate both signs directly, without calling the lifting routine in Ratios.py."""
    rows = (CALC / f"Pairs{conductor}.txt").read_text(encoding="utf-8").splitlines()
    primes = [int(pair.split(":")[0]) for pair in rows[1].split()]
    scale = int(rows[0].split()[3])
    values = {}
    for row in rows[2:]:
        left, right, residue, _, raw = map(int, row.split())
        assert raw % 25 == (residue * scale) % 25
        assert (left, right) not in values
        values[left, right] = residue
    assert set(values) == set(combinations(primes, 2))

    results = {}
    for nodes in combinations(primes, 4):
        if any(values[edge] % 5 == 0 for edge in combinations(nodes, 2)):
            continue
        i, j, x, y = nodes
        den = values[i, y] * values[j, x]
        a = values[i, x] * values[j, y]
        f = values[i, j] * values[x, y]
        candidates = [
            (tau, v, (1 - tau - v) % 25)
            for tau, v in product(range(25), repeat=2)
            if (tau + v) % 5 == 1 and (den * tau**2 - a) % 25 == 0 and (den * v**2 - f) % 25 == 0
        ]
        assert len(candidates) == 1
        results[nodes] = candidates[0]
    return results


def test_one_degree_signs_and_inconclusive_zero():
    first = quartets(1246)
    assert first[2251, 2851, 3851, 4651] == (8, 18, 0)
    assert first[2251, 2851, 3851, 18451] == (17, 14, 20)
    assert Counter(entry[2] for entry in first.values()) == {0: 3, 5: 1, 10: 1, 15: 2, 20: 2}
    second = quartets(2724)
    assert second[251, 601, 4051, 17401] == (2, 24, 0)
    assert Counter(entry[2] for entry in second.values()) == {0: 4}
