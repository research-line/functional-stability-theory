"""Exact bounded-product expansion of capped positive products."""

from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def tail(m, r):
    # Decompose [r,m) into aligned binary intervals, at most one per length.
    assert 0 <= r <= m and not m & (m - 1)
    a = m - r
    pos = m
    intervals = {}
    while a:
        size = 1 << (a.bit_length() - 1)
        pos -= size
        assert pos % size == 0
        assert size not in intervals
        intervals[size] = pos // size
        a -= size
    assert pos == r
    return intervals


def equality(a, b, groups):
    return sum((-1) ** ((tag & (a ^ b)).bit_count()) for tag in range(groups))


def exact(m, r, j):
    return sum(
        Q(equality(a, j // size, m // size), m // size)
        for size, a in tail(m, r).items()
    )


def table(left, right, cap):
    # Reordering back is unnecessary for a pointwise test.
    ys = sorted(right)
    m = len(ys)
    T = [[min(Q(a * b, cap), 1) for b in ys] for a in left]
    out = [[0] * m for _ in left]
    previous = Q(0)
    cost = Q(0)
    for z in sorted({x for row in T for x in row} - {0}):
        rows = [sum(x < z for x in row) for row in T]
        cost += (z - previous) * m.bit_length()
        for i, j in product(range(len(left)), range(m)):
            out[i][j] += (z - previous) * exact(m, rows[i], j)
        previous = z
    assert cost <= m.bit_length() and T == out
    return len(T) * m


def lower_triangular(m):
    # Exact inverse of the lower triangular all-ones matrix.
    def entry(a, b):
        return int(a >= b)

    for i, j in product(range(m), repeat=2):
        assert entry(i, j) - (entry(i - 1, j) if i else 0) == int(i == j)
    # The portion strictly above the diagonal is a sum of offset masks.
    for i, j in product(range(m), repeat=2):
        direct = min(Q(2) ** (i - j), 1)
        diag = sum(Q(j == i + k, 1 << k) for k in range(1, m))
        assert direct == entry(i, j) + diag


if __name__ == "__main__":
    rows = 0
    exact_entries = 0
    for level in range(11):
        m = 1 << level
        for r in range(m + 1):
            sets = tail(m, r)
            mask = sum(((1 << a) - 1) << (a * idx) for a, idx in sets.items())
            assert mask == (1 << m) - (1 << r)
            rows += 1
            if m <= 32:
                for j in range(m):
                    assert exact(m, r, j) == int(j >= r)
                    exact_entries += 1
        if m <= 16:
            lower_triangular(m)
    print("tails", rows, "Walsh entries", exact_entries)
    X = [0, Q(1, 13), 1, 21, 21, 2**80, 2**321, Q(1, 2**100)]
    Y = [2, 0, 7, Q(1, 11), 9, 2**120, 19, 9]
    print("capped entries", sum(table(X, Y, c) for c in (1, 3, 37, 2**180)))
