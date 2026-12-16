"""An integer certificate for the degree 68 example. Python 3.10+.
Tests finite arithmetic only. No library, e.g. a linear program, is needed.
All group multiplicities and markings are copied explicitly.
"""
from math import gcd

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

M = 68
U = [x for x in range(1, M) if gcd(x, M) == 1]

# Columns are in factor order. The three digits in a cell are the
# multiplicities in the order of the three weights (branch values 0, 1, infinity).
A = (1, 5, 62, 7, 13, 48, 34, 41, 61)
B = (1, 10, 57, 13, 21, 34, 29, 47, 60)
left = [
    (22, "000 000 100"), (18, "000 100 001"), (6, "000 010 030"),
    (17, "000 001 000"), (4, "100 020 010"), (4, "001 010 001"),
    (1, "040 001 000")
]
right = [
    (17, "000 000 001"), (19, "000 010 010"), (22, "000 001 000"),
    (7, "000 300 100"), (3, "010 000 200"), (3, "001 010 200"),
    (1, "300 100 002")
]
extra = [(1, "100 000 000"), (1, "010 000 000"), (1, "001 000 000")]


def degree_test(weights, rows, factor_order, ones):
    # All indices in this routine start at 1.
    assert sorted(factor_order) == [1, 2, 3]
    assert len(ones) == 3 and all(1 <= j <= 3 for j in ones)
    for i in range(0, 9, 3):
        triple = weights[i:i+3]
        assert min(triple) > 0 and max(triple) < M
        assert sum(triple) % M == 0 and gcd(M, *triple) == 1
    counts = [0]*9
    contributions = []
    residues = []
    for multiplicity, spec in rows:
        cells = spec.split()
        assert len(cells) == 3
        assert multiplicity > 0
        for cell in cells:
            assert len(cell) == 3
            assert sum(int(x) > 0 for x in cell) <= 1
        for j in range(3):
            one = int(cells[j][ones[j]-1])
            if one:
                assert one == 1
                earlier = factor_order[:factor_order.index(j+1)]
                assert all(cells[k-1] == "000" for k in earlier)
        x = [int(c) for c in ''.join(cells)]
        assert any(x)
        counts = [a + multiplicity*b for a, b in zip(counts, x)]
        w = sum(a*b for a, b in zip(x, weights)) % M
        residues.append(w)
        contributions.append(multiplicity*gcd(M, w))
    assert counts[::3] == counts[1::3] == counts[2::3]
    degrees = counts[::3]
    assert min(degrees) > 0
    upper = M*sum(degrees)-sum(contributions)
    print("degrees", degrees, "residues", residues, "credits", contributions,
          "total", sum(contributions), "bound", upper, "gcd", gcd(M, *residues))
    return upper, gcd(M, *residues)


def fold(t):
    return [t.count(j)-t.count(M-j) for j in range(1, 34)]


def det(mat):
    """Fraction-free elimination with row interchanges."""
    n = len(mat)
    assert n > 0 and all(len(row) == n for row in mat)
    a = [list(row) for row in mat]
    d, sign = 1, 1
    for i in range(n-1):
        if not a[i][i]:
            k = next((j for j in range(i+1, n) if a[j][i]), None)
            if k is None:
                return 0
            a[i], a[k] = a[k], a[i]
            sign *= -1
        p = a[i][i]
        for j in range(i+1, n):
            for k in range(i+1, n):
                x = p*a[j][k]-a[j][i]*a[i][k]
                assert x % d == 0
                a[j][k] = x//d
            a[j][i] = 0
        d = p
    return sign*a[-1][-1]


def minor(mat, cols):
    return det([[row[j-1] for j in cols] for row in mat])


def classes():
    assert len(U) == 32
    W = A + tuple(9*x % M for x in B)
    assert 9 == (-59) % M
    assert all(sum(t*x % M for x in A) == sum(t*59*x % M for x in B)
               for t in U)
    for v in (A, B):
        for t in range(1, M):
            row = [t*x % M for x in v]
            assert 0 in row or sum(row) in (4*M, 5*M)
    assert sum(x in (15, 19, 49, 53) for x in W) % 2 == 1
    G = [(i, i+34, M-2*i, 34) for i in range(1, 17)]+[W]
    for v in G:
        assert all(0 < x < M for x in v)
        for t in U:
            assert 2*sum(t*x % M for x in v) == M*len(v)
    print("witness", W)
    print("ages on the first half of the units")
    for v in (A, B, W[9:]):
        print([sum(t*x % M for x in v)//M for t in U if t < M//2])
    T = [[2*(t*j % M)-M for j in range(1, 34)] for t in U if t < M//2]
    R = [fold(v) for v in G]
    assert all(sum(x*y for x, y in zip(a, b)) == 0 for a in T for b in R)
    dt = minor(T, [*range(1, 15), 16, 17])
    dr = minor(R, [*range(1, 17), 18])
    print("determinants", dt, dr)
    assert dt == -1611400923519540560385711240380416 and dr == 1
    alt = tuple(range(1, M, 4))+(51,)
    V = R[:-1]+[fold(alt)]
    assert all(sum(x*y for x, y in zip(a, V[-1])) == 0 for a in T)
    dr2 = minor(V, [*range(1, 17), 18])
    print("comparison with the 17-standard tuple", dr2)
    assert dr2 == 2


if __name__ == "__main__":
    for w, r, o, h, k in [
        (A, left, (1, 2, 3), (1, 1, 1), -4),
        (B, right, (1, 3, 2), (2, 3, 2), -4),
    ]:
        assert degree_test(w, r, o, h) == (-68, 2)
        assert degree_test(w, r+extra, o, h) == (k, 1)
    classes()
    print("PASS")
