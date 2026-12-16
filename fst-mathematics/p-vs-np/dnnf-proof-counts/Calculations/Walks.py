"""Exact checks for the eight labelled moves and the walk polynomial."""

from collections import Counter
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def neighbours(h, v):
    x, y = divmod(v, h)
    for sign, shift in product((1, -1), (0, 1)):
        yield ((x + sign * (2 * y + shift)) % h) * h + y
        yield x * h + (y + sign * (2 * x + shift)) % h


def graph(h):
    rows = [Counter(neighbours(h, v)) for v in range(h * h)]
    for v, row in enumerate(rows):
        assert sum(row.values()) == 8
        assert all(rows[w][v] == a for w, a in row.items())
    return rows


def spectral(h):
    # 50 I - A^2 must be positive on constants-perp. Add 15 J / N.
    rows = graph(h)
    n = len(rows)
    mat = [
        [
            15 + n * (50 * (i == j) - sum(a * rows[v][j] for v, a in rows[i].items()))
            for j in range(n)
        ]
        for i in range(n)
    ]
    assert all(sum(row) == n for row in mat)
    den = 1
    for i, row in enumerate(mat):
        pivot = row[i]
        assert pivot > 0
        for j in range(i + 1, n):
            a = row[j]
            for k in range(j, n):
                x = pivot * mat[j][k] - a * row[k]
                mat[j][k], rem = divmod(x, den)
                assert not rem
        den = pivot


def catalogue(rows, d):
    paths = {(v,): 1 for v in range(len(rows))}
    for _ in range(d - 1):
        paths = {
            p + (w,): a * b for p, a in paths.items() for w, b in rows[p[-1]].items()
        }
    assert sum(paths.values()) == len(rows) * 8 ** (d - 1)
    for j in range(d):
        assert all(
            sum(a for p, a in paths.items() if p[j] == v) == 8 ** (d - 1)
            for v in range(len(rows))
        )
    return paths


def parity(words):
    ans = 0
    for w in words:
        ans ^= w
    return ans


def compare(h, d):
    rows = graph(h)
    n = len(rows)
    size = 1 << (n * d)
    all_bits = (1 << size) - 1
    # Bit j records the answer on input j.
    tests = []
    for i in range(n * d):
        width = 1 << i
        tests.append(all_bits // ((1 << width) + 1) << width)
    paths = catalogue(rows, d)
    reference = 0
    labelled = 0
    for path, count in paths.items():
        term = all_bits
        for i, v in enumerate(path):
            term &= tests[n * i + v]
        reference ^= term
        if count % 2:
            labelled ^= term
    state = tests[:n]
    for i in range(1, d):
        state = [tests[n * i + v] & parity(state[w] for w in rows[v]) for v in range(n)]
    assert parity(state) == reference
    assert reference and labelled == 0
    print(
        "walk",
        h,
        d,
        "labelled",
        sum(paths.values()),
        "distinct",
        len(paths),
        "words",
        size,
        "odd",
        reference.bit_count(),
        "wrong",
        (reference ^ labelled).bit_count(),
    )


if __name__ == "__main__":
    for modulus in range(2, 8):
        spectral(modulus)
    print("spectral SPD: h = 2 through 7")
    for layers in (3, 4):
        compare(2, layers)
