"""Independent arithmetic and bilingual regressions for FST-DE 1.14."""
import importlib.util
import json
import re
from fractions import Fraction
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1] / "fst-cosmology" / "dark-energy"
STEM = "FST-DE_DarkEnergy_Skeleton_v1_"
SPEC = importlib.util.spec_from_file_location("screening_v114", HERE / "screening_v114.py")
SCREEN = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SCREEN)
PUBLIC = json.loads((HERE / "screening_v114.json").read_text(encoding="utf-8"))
FIELDS = {"A": Fraction("9.752e-11"), "B": Fraction("4.876e-11")}
KEYS = ("A1", "A2", "B1", "B2")
TARGETS = ("1e-4", "1.2e-5", "1e-5", "1e-6", "1e-7", "9.8e-11")


def test_screening_report_reproduces():
    assert SCREEN.report() == PUBLIC
    assert tuple(row["target"] for row in PUBLIC["rows"]) == TARGETS
    assert {k: Fraction(v) for k, v in PUBLIC["max_field_difference_strict"].items()} == FIELDS


@pytest.mark.parametrize("key", KEYS)
def test_exact_brackets_and_display(key):
    """Raise rational endpoints to integer powers and compare by cross multiplication."""
    field = FIELDS[key[0]]
    power = 1 + int(key[1])
    for row in PUBLIC["rows"]:
        target = Fraction(row["target"])
        cell = row[key]
        lo, hi = Fraction(cell["lo"]), Fraction(cell["hi"])
        assert hi - lo == Fraction(1, 10**18)
        assert field * lo**power <= target < field * hi**power
        assert cell["passes_at_one"] is False
        assert target > field
        rounded = Fraction(cell["displayed"])
        delta = Fraction(1, 20000 if row["target"] == "9.8e-11" else 200)
        assert rounded - delta < lo < hi < rounded + delta


@pytest.mark.parametrize("key", KEYS)
def test_equality_is_not_a_pass(key):
    label, n = key[0], int(key[1])
    eps = SCREEN.SHELL_TOLERANCES[label]
    for boundary in (Fraction(1), Fraction(7, 3)):
        target = FIELDS[label] * boundary ** (n + 1)
        step = Fraction(1, 10**20)
        assert not SCREEN.passes(target, n, eps, boundary - step)
        assert not SCREEN.passes(target, n, eps, boundary)
        assert SCREEN.passes(target, n, eps, boundary + step)


@pytest.mark.parametrize("args", [(1, 0, 1, 1), (1, 3, 1, 1), (0, 1, 1, 1), (1, 1, -1, 1), (1, 1, 1, 0)])
def test_bad_inputs(args):
    with pytest.raises(ValueError):
        SCREEN.passes(*args)


def table(src):
    start = src.split(r"\label{tab:cassini-screening-matrix}", 1)[1]
    body = start.split(r"\midrule", 1)[1].split(r"\bottomrule", 1)[0]
    rows = []
    for line in body.strip().splitlines():
        cells = [part.strip().strip("$") for part in line.replace("{,}", ".").removesuffix(r"\\").split("&")]
        number = re.fullmatch(r"(?:(\d+\.\d+)\\times)?10\^\{(-\d+)\}", cells[0])
        assert number
        target = Fraction(number[1] or "1") * Fraction(10) ** int(number[2])
        rows.append((target, *cells[1:]))
    return rows


@pytest.mark.parametrize("lang", ["en", "de"])
def test_manuscript_numbers_and_signs(lang):
    src = (HERE / f"{STEM}{lang}.tex").read_text(encoding="utf-8")
    assert table(src) == [
        (Fraction(row["target"]), *(row[key]["displayed"] for key in KEYS)) for row in PUBLIC["rows"]
    ]
    assert r"D>D_{j,n}" in src
    assert r"\hbar H_0" in src
    assert r"w_\ell-w_S=\frac{2\kappa a}{3(e^{2\kappa a}-1)}>0" in src
    assert r"\frac{S(a)}{\ell(a)}=\frac{1-e^{-2\kappa a}}{1-e^{-2\kappa}}" in src
    assert "9.752" in src.replace("{,}", ".") and "4.876" in src.replace("{,}", ".")
    assert "287.7" in src.replace("{,}", ".") and "292.7" in src.replace("{,}", ".")
    assert "order-of-magnitude agreement." not in src
    pdf = (HERE / f"{STEM}{lang}.pdf").read_bytes()
    assert pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF")


def test_bilingual_references():
    inventories = []
    for lang in ("en", "de"):
        tex = (HERE / f"{STEM}{lang}.tex").read_text(encoding="utf-8")
        entries = re.findall(r"\\bibitem\{([^}]+)\}", tex)
        cited = {k.strip() for group in re.findall(r"\\cite(?:\[[^\]]+\])?\{([^}]+)\}", tex) for k in group.split(",")}
        assert len(entries) == len(set(entries)) == 45
        assert cited == set(entries)
        assert "10.5281/zenodo.19036235" in tex
        assert "10.5281/zenodo.25166700" in tex and "10.5281/zenodo.25173201" in tex
        inventories.append((entries, re.findall(r"\\doilink\{(10\.[^}]+)\}", tex)))
    assert inventories[0] == inventories[1]
