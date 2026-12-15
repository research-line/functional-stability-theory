"""Integral matching test in the standard period lattices, with no splitting extension.
SageMath. No numerical periods. The general proof is independent of these finite tests.
"""

import json
from itertools import combinations, product
from math import comb

from sage.all import QQ, ZZ, gcd, identity_matrix, matrix, prime_divisors, prod, vector


def arrangements(B):
    if not B:
        yield []
        return
    for j in range(1, len(B)):
        for t in arrangements(B[1:j] + B[j + 1 :]):
            yield [(B[0], B[j])] + t


def assembly(m, pair):
    rows = []
    for T in arrangements(tuple(range(m))):
        for chosen in product(*(pair(i, j) for i, j in T)):
            z = {0: 1}
            for (i, j), w in zip(T, chosen):
                z = {
                    n + ((r // 2) << i) + ((r % 2) << j): u * a
                    for n, u in z.items()
                    for r, a in enumerate(w)
                    if a
                }
            rows.append([z.get(n, 0) for n in range(1 << m)])
    return matrix(ZZ, rows)


def discs(D, f):
    m = len(f)
    j = m // 2
    rank = comb(m, j)
    picks = []
    for h in range(j + 1):
        block = [
            S for S in combinations(range(m), h) if all(2 * sum(i >= l for i in S) <= m - l for l in range(m))
        ]
        assert len(block) == comb(m, h) - (comb(m, h - 1) if h else 0)
        picks.extend(block)
    assert len(picks) == rank
    det = ZZ(1)
    ex = ZZ(1)
    for p in prime_divisors(ZZ(abs(D)) * prod(f)):
        v = ZZ(D).valuation(p)
        w = sorted(2 * ZZ(x).valuation(p) + v for x in f)
        cost = rank * sum(w) - 2 * sum(sum(w[i] for i in S) for S in picks)
        assert cost % 2 == 0 and cost >= 0
        det *= p ** (cost // 2)
        b = max([0] + [(sum(w[m - k :]) + 1) // 2 - ZZ(comb(k, j)).valuation(p) for k in range(j, 2 * j + 1)])
        ex *= p**b
    return det, ex


def cm(D, f):
    m = len(f)
    j = m // 2
    t = D % 2
    n = (t * t - D) // 4

    def pairs(i, h):
        a, b = f[i], f[h]
        d = int(gcd(a, b))
        out = [[n * a * b, -t * a, 0, 1], [0, a // d, -b // d, 0]]
        A = matrix(ZZ, [[0, -n * a * a], [1, t * a]])
        B = matrix(ZZ, [[0, -n * b * b], [1, t * b]])
        I = identity_matrix(ZZ, 2)
        U = b * A.tensor_product(I) + a * I.tensor_product(B) - a * b * t * identity_matrix(ZZ, 4)
        assert all((U * vector(ZZ, row)).is_zero() for row in out)
        assert U.rank() == 2
        assert list(matrix(ZZ, out).elementary_divisors()) == [1, 1]
        return out

    M = assembly(m, pairs)
    # Row Hermite form takes a basis of the LATTICE generated, not the rational span.
    H = M.hermite_form(include_zero_rows=False)
    rank = comb(m, j)
    assert H.nrows() == rank and list(H.elementary_divisors()) == [1] * rank
    G = (
        matrix(ZZ, H.nrows(), 1 << m, lambda r, c: (-1) ** int(c).bit_count() * H[r, (1 << m) - 1 - c])
        * H.transpose()
    )
    assert G.is_symmetric()
    det, ex = discs(D, f)
    elementary = G.elementary_divisors()
    assert abs(G.det()) == det and elementary[-1] == ex
    return {
        "D": D,
        "f": f,
        "generators": int(M.nrows()),
        "rank": rank,
        "index": 1,
        "discriminant": str(det),
        "exponent": str(ex),
        "smith": [str(x) for x in elementary],
    }


def negative():
    # The four index-3 sublattices with four distinct reductions.
    L = [matrix(QQ, [[1, 0], [r, 3]]) for r in range(3)] + [matrix(QQ, [[3, 0], [0, 1]])]

    def pair(i, j):
        z = L[i].inverse() * matrix(QQ, [[0, 1], [-1, 0]]) * L[j].inverse().transpose()
        b = vector(ZZ, (z * z.denominator()).list())
        return [[int(t // gcd(list(b))) for t in b]]

    M = assembly(4, pair)
    d = [int(v) for v in M.elementary_divisors() if v]
    assert d == [1, 3]
    return d


profiles = [
    [1, 1],
    [1, 2],
    [6, 10],
    [1, 1, 1, 1],
    [1, 1, 2, 3],
    [2, 4, 8, 16],
    [2, 3, 5, 7],
    [1, 3, 9, 9],
    [1] * 6,
    [1, 1, 2, 3, 4, 6],
    [1, 2, 4, 8, 8, 16],
    [1, 3, 3, 5, 9, 15],
]
out = []
for d in [-3, -4, -7, -8, -15, -20, -24, -163]:
    for f in profiles:
        out.append(cm(d, f))
for d, f in [(-4, [1, 1, 1, 2, 2, 3, 4, 6]), (-3, [1] * 8)]:
    out.append(cm(d, f))
print(json.dumps({"noncm": negative(), "profiles": out}, separators=(",", ":")))
