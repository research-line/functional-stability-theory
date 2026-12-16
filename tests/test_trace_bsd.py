"""Audit the released BSD trace-kernel package with standard Python."""

import csv
import hashlib
import re
import zipfile
from math import comb, prod
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1] / "fst-mathematics/bsd/trace-kernels"
CHECKS = PACKAGE / "Calculations"


def test_release_bytes():
    with (PACKAGE / "SHA256.tsv").open(encoding="utf-8", newline="") as stream:
        entries = list(csv.DictReader(stream, delimiter="\t"))
    files = {entry["File"] for entry in entries}
    members = {
        "Calibrate.py", "Candidates.json", "Curve.py", "Dyadic.py", "Index.py",
        "LIESMICH.md", "Manin2724.txt", "NormLocal.py", "Output.txt", "Pair.json",
        "README.md", "SHA256SUMS", "Symbols.py", "Ternary.py", "Units.py", "Verify.py",
    }
    paper = {f"TraceBSD_{lang}.{ext}" for lang in ("en", "ger") for ext in ("pdf", "tex")}
    assert len(entries) == len(files) == 21
    assert files == paper | {"Trace_checks.zip"} | {"Calculations/" + name for name in members}
    for entry in entries:
        path = (PACKAGE / entry["File"]).resolve()
        assert PACKAGE in path.parents
        data = path.read_bytes()
        assert len(data) == int(entry["Bytes"])
        assert hashlib.sha256(data).hexdigest() == entry["SHA256"]
    archive = PACKAGE / "Trace_checks.zip"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
        "220c2f99ebf352ca3fd4dc6e1133e6af5952deb6ee58344ebec73aaf16618438"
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


def manuscripts():
    return [(PACKAGE / f"TraceBSD_{lang}.tex").read_text(encoding="utf-8") for lang in ("en", "ger")]


def test_character_products_and_tamagawa_numbers():
    # The full circulant has row sum zero. Its directed principal
    # cofactor times p is the product over nontrivial characters.
    def cofactor(row):
        n = len(row) - 1
        a = [[row[(i - j) % len(row)] for j in range(n)] for i in range(n)]
        partial = {0: 1}
        for values in a:
            out = {}
            for mask, w in partial.items():
                for j, v in enumerate(values):
                    bit = 1 << j
                    if v and not mask & bit:
                        sign = (-1)**bin(mask >> j).count("1")
                        out[mask | bit] = out.get(mask | bit, 0) + w * v * sign
            partial = out
        return partial[(1 << n) - 1]

    log = (CHECKS / "Output.txt").read_text(encoding="utf-8")
    rows = re.findall(r"^p (\d+) row \[([0-9, -]+)\] moments \[0, 0, (\d+)\] norm (\d+)$", log, re.M)
    assert [int(r[0]) for r in rows] == [5, 7, 11]
    for code, data, b, norm in rows:
        p = int(code)
        c = list(map(int, data.split(", ")))
        assert len(c) == p and sum(c) == 0
        assert p*cofactor(c) == int(norm)
        assert sum(comb(j, 2)*v for j, v in enumerate(c)) % p == int(b) != 0
        tam = prod(t**(p-1) for q, t in [(2, 3), (3, 2), (227, 1)] if pow(q, p-1, p*p) == 1)
        assert p*p*tam == int(norm)
        for tex in manuscripts():
            assert rf"{p}&\(({data.replace(' ', '')})\)&{b}&" in tex
            assert rf"{p}&{p-1}&{p*p}&{tam}&{norm}\\" in tex


def test_reductions_and_joint_local_ranks():
    log = (CHECKS / "Output.txt").read_text(encoding="utf-8")
    rows = re.findall(r"^basis (\d+) (\d+) (\d+) \((\d+), (\d+)\) \(1, (\d+)\)$", log, re.M)
    assert len(rows) == 6
    for p in (5, 7, 11):
        slopes = set()
        for code, ell, order, x, y, slope in rows:
            if int(code) != p:
                continue
            q = int(ell)
            slopes.add(int(slope) % p)
            assert int(order) % p == 0 and int(order) % (p*p) != 0
            assert (int(y)**2 - int(x)**3 + int(x)**2 + 149*int(x) - 753) % q == 0
            for tex in manuscripts():
                assert rf"{p}&{q}&{order}&\(({x},{y})\)&{slope}\\" in tex
        assert len(slopes) == 2
        upper = p - 1 + (10 if p == 11 else 0)
        assert f"local {p} {p}\n" in log
        assert f"with relative units {p} {2*p-1} [" in log
        if p == 11:
            assert "with relative pairs 11 31 [" in log
        for tex in manuscripts():
            assert rf"{p}&{p}&{2*p-1}&{p+upper}&{upper}\\" in tex
    assert log.endswith("All seven checks passed.\n")


def test_intermediate_field_reconstruction():
    for n in range(1, 10):
        for p in (5, 7, 11):
            seen = set()
            for mask in range(1 << (n - 1)):
                ends = [0] + [j for j in range(1, n) if mask & (1 << (j - 1))] + [n]
                blocks = list(zip(ends, ends[1:]))
                powers, half_ranks = [], []
                for j in range(n+1):
                    w = sum(p**min(a, j)*(max(b, j) - max(a, j)) for a, b in blocks)
                    s = [min(b, j) - min(a, j) for a, b in blocks]
                    assert sum(s) == j
                    power = sum(max(b, j)*(p**min(b, j) - p**min(a, j)) for a, b in blocks)
                    assert power + w + j == n*p**j
                    assert (w == p**j*(n-j)) == (j in ends)
                    powers.append(w)
                    half_ranks.append(sum(h > 0 for h in s))
                seen.add(tuple(powers))
                if (p, n) == (5, 3):
                    tag = "+".join(str(b-a) for a, b in blocks)
                    values = "&".join(map(str, powers[1:-1] + half_ranks[1:]))
                    for tex in manuscripts():
                        assert rf"\({tag}\)&{values}\\" in tex
            assert len(seen) == 1 << (n-1)
