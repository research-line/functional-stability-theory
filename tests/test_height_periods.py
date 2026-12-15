"""Exercise the calculator for the conditional classification of elliptic periods."""

import hashlib
import json
import runpy
import subprocess
import sys
import zipfile
from itertools import combinations, permutations
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1] / "fst-mathematics" / "bsd" / "height-periods"
CALC = PAPER / "Calculations"


def test_height_periods_release():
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

    editions = {f"HeightPeriods_{lang}.{ext}" for lang in ("en", "ger") for ext in ("tex", "pdf")}
    with zipfile.ZipFile(PAPER / "Height_checks.zip") as archive:
        assert archive.testzip() is None
        names = set(archive.namelist())
        assert len(names) == len(archive.infolist()) == 13
        assert all(Path(name).name == name for name in names)
        assert paths == {f"Calculations/{name}" for name in names} | editions | {"Height_checks.zip"}
        for name in names:
            assert archive.read(name) == (CALC / name).read_bytes()
    for name in editions:
        if name.endswith(".pdf"):
            assert (PAPER / name).read_bytes().startswith(b"%PDF-")
        else:
            text = (PAPER / name).read_text(encoding="utf-8")
            assert "2724" in text and "1681/144" in text
            assert "eq:lowest" in text and "eq:dimension" in text
    subprocess.run([sys.executable, "-B", "Replay.py", "check"], cwd=CALC, check=True)


def test_all_nonempty_four_by_four_minors():
    classify = runpy.run_path(str(CALC / "Degree.py"))["classify"]
    checked = 0
    for s in range(1, 5):
        sets = list(combinations(range(1, 5), s))
        for rows in sets:
            for cols in sets:
                data = []
                for p in permutations(cols):
                    odd = sum(x > y for i, x in enumerate(p) for y in p[i + 1 :]) % 2
                    data.append([(-1) ** odd, 0, 1, list(zip(rows, p, strict=True))])
                report = classify(data)
                assert report["a,b,j,d"] == [(0, 1, s, 1)]
                for field in ("CM", "non-CM"):
                    assert report[field] == {"P": True, "P*": True, "Wan": s + 2}
                checked += 1
    assert checked == 69


def test_sign_scaling_and_localization():
    classify = runpy.run_path(str(CALC / "Degree.py"))["classify"]
    example = json.loads((CALC / "Example.json").read_text(encoding="utf-8"))
    example[1][-1][0].reverse()
    assert classify(example)["a,b,j,d"] == [(0, 1, 2, 1)]
    example[1][0] = 1
    out = classify(example)
    assert out["a,b,j,d"] == [(0, 1, 2, 2)]
    assert out["CM"] == {"P": False, "P*": True, "Wan": None}
    assert out["non-CM"] == {"P": False, "P*": False, "Wan": None}
    assert classify([["2/3", 2, -1, [[1, 2]]]])["CM"]["Wan"] == 4
    assert classify([["2/3", 2, -1, [[1, 2]]]])["non-CM"]["Wan"] is None
    gone = [[1, -3, -1, [[1, 2]]], ["-2/2", -3, -1, [[2, 1]]]]
    assert classify(gone)["non-CM"]["Wan"] == 0
    assert classify(gone + [[1, 0, 0, []]])["non-CM"]["Wan"] == 1
