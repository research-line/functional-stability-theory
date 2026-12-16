"""Exact dyadic clipping. The examples below use sparse, very long rows."""

from fractions import Fraction as Q
from functools import lru_cache


def power(j):
    u = (64 * (j + 1)) ** 2
    return 1 << (u - 1).bit_length()


def delta(r):
    n = r.bit_length() - 1
    assert 2**n == r and n > 0
    return Q(1, 8 * 2 ** ((n + 1) // 2))


@lru_cache(None)
def clipped(r, x):
    d = delta(r)
    return min(1, max(0, (x - d) / (1 - 2 * d)))


def run(r, seq, left=0):
    # The input is a partition into constant intervals on the real line.
    i = next(i for i, (lower, h, z) in enumerate(seq) if lower <= left < h)
    if left + r <= seq[i][1]:
        return seq[i][2]
    s = r // 2
    assert s >= 1
    return clipped(r, Q(run(s, seq, left) + run(s, seq, left + s), 2))


def flip(seq, j):
    p = []
    for a, b, z in seq:
        if a <= j < b:
            if j > a:
                p.append((a, j, z))
            p.append((j, j + 1, 1 - z))
            if b > j + 1:
                p.append((j + 1, b, z))
        else:
            p.append((a, b, z))
    return p


J = Q(1)
for n in range(1, 81):
    r = 2**n
    J /= 1 - 2 * delta(r)
    assert J < 2
for j in range(1, 50001):
    r = power(j)
    assert Q(2 * (j + 1), r) < delta(r)
print("thresholds", 50000, "levels", 80, "first removal scale", power(1))

compared = 0
for j in (1, 2, 3, 4, 8, 15, 16, 31, 40, 63, 128):
    r = power(j)
    for x in (0, r // 2 - j // 2, r - j):
        for val in (0, 1):
            s = [(-1, x, val), (x, x + j, 1 - val), (x + j, r + 1, val)]
            assert run(r, s) == val
            for h in (0, 1, x, x + j - 1, r // 4, r // 2, r - 2, r - 1):
                a = run(r, flip(s, h))
                assert a == val
                compared += 1
print("single substitutions at a removal scale", compared)

# Test that an actual transition can still be resolved at fine scale.
for n in (10, 12, 16, 20, 24):
    r = 2**n
    altered = 0
    cases = set()
    for x in (r // 8, r // 4, r // 3, 5 * r // 11, r // 2, r - 16):
        s = [(0, x, 0), (x, r, 1)]
        out = run(r, s)
        for t in range(n):
            for d in (-1, 0, 1):
                for h in (x + d + 2**t, x + d - 2**t):
                    if not (0 <= h < r) or (x, h) in cases:
                        continue
                    cases.add((x, h))
                    diff = abs(out - run(r, flip(s, h)))
                    assert diff <= Q(2, r)
                    altered += int(diff > 0)
    assert altered > 0
    print("row", r, "distinct substitutions", len(cases), "altered", altered)
