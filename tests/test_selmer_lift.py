"""Independent checks for the cyclotomic Selmer paper and its examples."""

import csv
import hashlib
import itertools
import zipfile
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1] / "fst-mathematics/bsd/selmer-lift"
DEMO = PAPER / "Calculations"


def check_manifest(folder, entries):
    with (folder / "SHA256.tsv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    paths = {row["File"] for row in rows}
    assert len(rows) == len(paths) == entries
    for row in rows:
        path = (folder / row["File"]).resolve()
        assert folder in path.parents
        data = path.read_bytes()
        assert int(row["Bytes"]) == len(data)
        assert row["SHA256"] == hashlib.sha256(data).hexdigest()
    return paths


def test_published_archive_and_unpacked_files():
    files = check_manifest(PAPER, 28)
    members = check_manifest(DEMO, 22) | {"SHA256.tsv"}
    assert files == {"Calculations/" + name for name in members} | {
        "SelmerLift_en.tex",
        "SelmerLift_ger.tex",
        "SelmerLift_en.pdf",
        "SelmerLift_ger.pdf",
        "Lift_checks.zip",
    }
    archive = PAPER / "Lift_checks.zip"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
        "269e76c7456f4e189484cccf0d8c3d68d70d2596ace62aa051385ecd6c1ce6f1"
    )
    with zipfile.ZipFile(archive) as z:
        assert len(z.namelist()) == len(members)
        assert set(z.namelist()) == members
        for name in members:
            assert z.read(name) == (DEMO / name).read_bytes()


def reduced_image(exponent, source):
    """Enumerate multiplication by 5**(source-1) on the paired group."""
    modulus = 5 ** min(exponent, source)
    multiplier = 5 ** (source - 1)
    pairs = itertools.product(range(modulus), repeat=2)
    return {(multiplier * x % modulus, multiplier * y % modulus) for x, y in pairs}


def test_two_finite_lengths_and_a_free_pair():
    # Up through exponent 3, a column of length 3 models a free column.
    counts = [
        [len(reduced_image(e, j)) for j in (1, 2, 3)]
        for e in (1, 2, 3)
    ]
    assert counts == [[25, 1, 1], [25, 25, 1], [25, 25, 25]]
    assert 5 ** (2 * min(2, 2)) == 5 ** (2 * min(3, 2)) == 625


def test_same_order_different_multiplication_images():
    pairs = itertools.product(range(25), repeat=2)
    vectors = itertools.product(range(5), repeat=4)
    first = {tuple(5 * x % 25 for x in pair) for pair in pairs}
    second = {tuple(5 * x % 5 for x in vec) for vec in vectors}
    assert (len(first), len(second)) == (25, 1)
