"""Exact matrix certificate for boxes with a short periodic direction.
Python 3 + python-flint. Compares cubical curvature, tree and anchor removed,
with a product containing only the transverse coexact modes. No numerical logs.
"""

import itertools as it
import math
import random
from fractions import Fraction

from flint import fmpz_mat


def transverse(shape):
    a = list(it.product(*(range(s) for s in shape)))
    edges = {
        (v, j): v[:j] + (v[j] + 1,) + v[j + 1 :]
        for v in a
        for j in range(len(shape))
        if v[j] + 1 < shape[j]
    }
    return a, edges


def tree(vertices, edges, seed):
    # Kruskal with arbitrary priorities
    use = list(edges)
    random.Random(seed).shuffle(use)
    link = {v: v for v in vertices}

    def root(v):
        while link[v] != v:
            v = link[v]
        return v

    t = set()
    for e in use:
        v = root(e[0])
        w = root(edges[e])
        if v != w:
            t.add(e)
            link[v] = w
    assert len(t) == len(vertices) - 1
    return t


def gram(L, shape, c, s, d, seed):
    # A two by two rotation (cos,sin)=(c/d,s/d) or one real mode
    assert c * c + s * s == d * d
    h = 1 if s == 0 else 2
    Id = ((d, 0), (0, d))
    W = ((c, -s), (s, c))
    a, E = transverse(shape)
    T = tree(a, E, seed)
    root = a[seed % len(a)]
    free_edges = [(i, v, j) for i in range(L) for v, j in E if i != 0 or (v, j) not in T]
    free_edges.extend([(L - 1, v, -1) for v in a if v != root])
    at = {e: h * j for j, e in enumerate(free_edges)}
    faces = []
    # transverse squares
    for i in range(L):
        for v, j in E:
            for axis in range(j + 1, len(shape)):
                if (v, axis) in E:
                    faces.append(
                        [
                            (1, (i, v, j), Id),
                            (1, (i, E[v, j], axis), Id),
                            (-1, (i, E[v, axis], j), Id),
                            (-1, (i, v, axis), Id),
                        ]
                    )
    # mixed squares
    for i in range(L):
        for v, j in E:
            w = E[v, j]
            faces.append(
                [
                    (1, (i, v, -1), Id),
                    (1, ((i + 1) % L, v, j), W if i == L - 1 else Id),
                    (-1, (i, w, -1), Id),
                    (-1, (i, v, j), Id),
                ]
            )
    D = fmpz_mat(h * len(faces), h * len(free_edges))
    for k, p in enumerate(faces):
        for sign, e, R in p:
            if e not in at:
                continue
            for i, j in it.product(range(h), repeat=2):
                D[h * k + i, at[e] + j] = sign * R[i][j]
    A = D.transpose() * D
    assert len(free_edges) == L * len(E)
    det = Fraction(int(A.det()), d ** (2 * A.nrows()))
    return det, len(free_edges), h


def polynomial(L, nu, t):
    # product_j (nu+2-2 cos((theta+2pi j)/L)), cos theta=t
    p, q = 2, nu + 2
    for _ in range(1, L):
        p, q = q, (nu + 2) * q - p
    return q - 2 * t


def spectral(L, shape, t):
    # path eigenvalues in a 2- or 3-site open interval
    modes = {2: [0, 2], 3: [0, 1, 3]}
    return math.prod(
        polynomial(L, sum(js), t) ** max(0, sum(j != 0 for j in js) - 1)
        for js in it.product(*(modes[axis] for axis in shape))
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    cases = 0
    for L, shape in [(4, (2, 2)), (4, (2, 2, 2)), (5, (2, 2, 3)), (6, (2, 3, 3)), (4, (3, 3, 3))]:
        base = spectral(L, shape, Fraction(1))
        checks = [(1, 0, 1), (-1, 0, 1), (0, 1, 1), (3, 4, 5), (-3, 4, 5)]
        for seed in (0, 17):
            for c, s, d in checks:
                det, r, h = gram(L, shape, c, s, d, seed)
                ref = spectral(L, shape, Fraction(c, d)) ** h
                assert det == ref and (det == base**h if c == d else det > base**h), (
                    L,
                    shape,
                    seed,
                    c,
                    s,
                    d,
                )
                cases += 1
        print(
            "L",
            L,
            "shape",
            shape,
            "scalar coordinates",
            r,
            "det(I) digits",
            len(str(base)),
            "anti-periodic determinant ratio",
            str(spectral(L, shape, Fraction(-1)) / base),
        )
    print("exact matches", cases, "of", cases)
