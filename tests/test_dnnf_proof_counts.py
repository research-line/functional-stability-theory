"""Audit the released DNNF proof-count package with standard Python."""

import csv
import hashlib
import re
import zipfile
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1] / "fst-mathematics/p-vs-np/dnnf-proof-counts"
CHECKS = PACKAGE / "Calculations"


def test_release_bytes():
    with (PACKAGE / "SHA256.tsv").open(encoding="utf-8", newline="") as stream:
        entries = list(csv.DictReader(stream, delimiter="\t"))
    files = {entry["File"] for entry in entries}
    members = {
        "Additive.py", "Affine.py", "Certificates.py", "Clipping.py", "Degree.py",
        "Field.py", "Intervals.py", "LIESMICH.md", "Margin.py", "Output.txt",
        "Powers.py", "Rational.py", "README.md", "Selection.py", "Separation.py",
        "Switches.py", "Verify.py", "Walks.py", "SHA256SUMS",
    }
    paper = {f"ProofTrees_{lang}.{ext}" for lang in ("en", "ger") for ext in ("pdf", "tex")}
    assert len(entries) == len(files) == 24
    assert files == paper | {"ProofTrees_checks.zip"} | {"Calculations/" + name for name in members}
    for entry in entries:
        path = (PACKAGE / entry["File"]).resolve()
        assert PACKAGE in path.parents
        data = path.read_bytes()
        assert len(data) == int(entry["Bytes"])
        assert hashlib.sha256(data).hexdigest() == entry["SHA256"]
    archive = PACKAGE / "ProofTrees_checks.zip"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
        "96d0731a335cf0b6d53d08bb32efa8025b83272186f1510ac8f819332f6316e9"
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
    return [(PACKAGE / f"ProofTrees_{lang}.tex").read_text(encoding="utf-8") for lang in ("en", "ger")]


def test_walsh_spectrum_and_extra_coordinate():
    # Compute the full transform on a small example by direct summation.
    # Append the extra sign bit and check exactly which half becomes zero.
    def parity(x):
        return x.bit_count() & 1

    sign = [(-1)**(((x & 3) == 3) ^ parity(x & y)) for y in range(8) for x in range(8)]
    odd = sign + [-a for a in sign]
    for v in range(8):
        for u in range(8):
            b = u + 8*v
            target = 8 * (-1)**(((v & 3) == 3) ^ parity(u & v))
            assert sum(a * (-1)**parity(j & b) for j, a in enumerate(sign)) == target
            assert sum(a * (-1)**parity(j & b) for j, a in enumerate(odd)) == 0
            assert sum(a * (-1)**parity(j & (b + 64)) for j, a in enumerate(odd)) == 2*target
    assert all(sum(a*sign[j ^ h] for j, a in enumerate(sign)) == 0 for h in range(1, 64))
    assert all(odd[j] == -odd[j ^ 64] for j in range(128))


def test_clipping_at_ties_and_integer_thresholds():
    for score in range(1, 15):
        for i in range(score + 1):
            for j in range(score - i + 1):
                parts = (i, j, score - i - j)
                for b in range(1, 16):
                    total = sum(min(z, b) for z in parts)
                    if score <= b:
                        assert total == score
                    else:
                        assert b <= total <= score
                for a in range(1, 10):
                    w = sum(min(z, a + 2) for z in parts)
                    if score > a:
                        assert w >= a + 1
                    else:
                        assert w == score


def test_powers_table_and_reference_counts():
    log = (CHECKS / "Output.txt").read_text(encoding="utf-8")
    headers = re.findall(r"^--- (\w+)$", log, re.M)
    assert len(set(headers)) == len(headers) == 14
    assert {s.stem for s in CHECKS.glob("*.py")} == set(headers) | {"Verify"}
    pattern = (r"^a,q,d,t (\d+) (\d+) (\d+) (\d+) inputs (\d+) power sums (\d+) "
               r"scaled coefficients (\d+) remainder coordinates (\d+)$")
    rows = [list(map(int, row)) for row in re.findall(pattern, log, re.M)]
    assert len(rows) == 6
    texts = manuscripts()
    for a, q, d, t, count, sums, coeff, bits in rows:
        assert sums == count * d*d * (1 << a)
        assert coeff == count * d * (1 << a)
        assert bits == count * t
        row = "&".join(f"{n:,}" for n in (a, q, d, t, count, sums, coeff)).replace(",", r"\,")
        for tex in texts:
            assert row + r"\\" in tex
    assert [sum(t) for t in list(zip(*rows))[-3:]] == [12224, 5248, 596]
    assert "two-row butterflies 69904 signs checked 139808" in log
    assert "root enclosures 76 exterior signs 228" in log


def test_manuscript_equations_and_references():
    languages = manuscripts()
    equations = [re.findall(r"\\\[(.*?)\\\]", t, re.S) for t in languages]
    assert len(equations[0]) == 100
    assert [" ".join(x.split()) for x in equations[0]] == [
        " ".join(x.split()) for x in equations[1]
    ]
    for text in languages:
        assert len(re.findall(r"^\\markpage\{", text, re.M)) == 54
        assert re.findall(r"\\report\{\[(\d+)\]", text) == [str(i) for i in range(1, 30)]
        assert "https://hexagonmath.org/2612.02143v1" in text
        assert "https://creativecommons.org/licenses/by/4.0/" in text
