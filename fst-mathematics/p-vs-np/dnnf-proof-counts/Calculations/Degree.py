"""Integer sanity checks of the parameters and of the covering lemma."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod


if not __debug__:
    raise RuntimeError("Enable assertions")


def degree(d):
    B = d**3
    b = 2 * B // 3 - 1
    assert b >= d and b * (B + 1) <= 2 * B * B // 3
    p = Q(comb(b, d), comb(B, d))
    assert p == prod(Q(b - j, B - j) for j in range(d))
    # (b-j)/(B-j) >= (2/3)(1-r), where r <= 1/2.
    r = Q(d + 5, 2 * (B - d + 1))
    assert 2 * r <= 1 and 2 * d * d * r <= 4
    assert Q(2, 3) ** d * (1 - r) ** d <= p <= Q(2, 3) ** d
    if d <= 10:
        print("degree", d, "bins", B, "chosen", b, "probability", p)


def cover():
    # Exhaust the small case. Relative frequency for every pair of bins.
    pairs = list(combinations(range(8), 2))
    choices = list(combinations(range(8), 4))
    coverage = [set(combinations(C, 2)) for C in choices]
    assert {sum(e in c for c in coverage) for e in pairs} == {15}
    left = set(pairs)
    used = []
    while left:
        j = max(range(len(coverage)), key=lambda a: len(coverage[a] & left))
        gain = coverage[j] & left
        assert Q(len(gain), len(left)) >= Q(15, 70)
        left -= gain
        used.append(j)
    assert set().union(*(coverage[j] for j in used)) == set(pairs)
    print("degree 2 greedy", len(used), "blocks", [choices[j] for j in used])


def power():
    assert Q(25, 32) ** 4 < Q(1, 2)
    assert Q(9, 2) ** 5 < 2**12
    assert Q(9, 11) > Q(4, 5)
    assert Q(1, 12) - Q(1, 13) > Q(1, 160)
    assert Q(7, 64) * (Q(1, 3) - Q(1, 256)) - Q(7, 256) > Q(1, 128)
    # e^(32/13) > 10 by a partial sum.
    term = total = Q(1)
    for i in range(1, 9):
        term *= Q(32, 13 * i)
        total += term
    assert total > 10
    for K in range(2, 4097):
        d = 0
        while 3**d < 8 * K * 2**d:
            d += 1
        ell = 8 * (32 * d - 1).bit_length()
        assert 32 * d <= 2 ** (ell // 8)
        assert Q(2, 3) ** d * K <= Q(1, 8)
        assert K * (Q(2, 3) + Q(1, 32 * d)) ** d < Q(1, 4)
    print("power checks", 4095, "K values")


if __name__ == "__main__":
    for d in range(2, 201):
        degree(d)
    cover()
    power()
