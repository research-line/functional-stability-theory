"""Independent finite path test and a floating-point Airy convergence check.
The spectral test does not certify the error terms of the theorem.
"""

from itertools import product, combinations
from collections import Counter
import numpy as np
from scipy.special import ai_zeros
from scipy.linalg import eigh_tridiagonal


def check(d):
    def nxt(p, i):
        b = list(p)
        b[i] += 1
        return tuple(b)

    v = set(product(range(d + 1), range(3), range(2)))
    graph = {x: [] for x in v}
    faces = set()
    for x in v:
        for i in range(3):
            y = nxt(x, i)
            if y in v:
                graph[x].append(y)
                graph[y].append(x)
        for i, j in combinations(range(3), 2):
            a = nxt(x, i)
            b = nxt(x, j)
            c = nxt(a, j)
            if c in v:
                faces.add(frozenset([(x, a), (x, b), (a, c), (b, c)]))
    incidence = Counter(e for p in faces for e in p)
    paths = {}
    s = (0, 0, 0)
    t = (d, 0, 0)

    def step(p):
        x = p[-1]
        if len(p) - 1 + d - x[0] + x[1] + x[2] > d + 2:
            return
        if x == t:
            if len(p) == d + 3:
                e = frozenset((min(a, b), max(a, b)) for a, b in zip(p, p[1:]))
                cuts = [a[0] for a, b in zip(p, p[1:]) if a[0] == b[0]]
                u, v = cuts
                assert u < v
                branch = p[u + 1][1:]
                assert branch in [(0, 1), (1, 0)]
                assert e not in paths
                paths[e] = (branch[0], u, d - v)
                assert sum(
                    incidence[f] for f in e if f[0][0] != f[1][0]
                ) == 2 * d + branch[0] * (v - u)
            return
        for y in graph[x]:
            if y not in p:
                step(p + [y])

    step([s])
    assert len(set(paths.values())) == len(paths) == d * (d + 1)
    pairs = 0
    for A, B in combinations(paths, 2):
        a, u, v = paths[A]
        b, w, x = paths[B]
        flip = A ^ B in faces
        assert flip == (a == b and abs(u - w) + abs(v - x) == 1)
        if flip:
            assert len((A ^ B) & A) == 2
            pairs += 1
    assert pairs == 2 * d * (d - 1)
    return len(paths), pairs


sizes = np.array([check(d) for d in range(2, 17)]).sum(axis=0)
print("d=2..16, exact detours and undirected flips:", *sizes)
zeros = -ai_zeros(2)[0] * 2 ** (-1 / 3)
gap = zeros[1] - zeros[0]
print("Airy limit", *["%.10f" % x for x in zeros], "spacing %.10f" % gap)
print("h       e1         e2         spacing    spacing error")
prev = 1
for h in (0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125):
    m = int(20 / h)
    diag = h**-2 + h * np.arange(m + 1)
    e = eigh_tridiagonal(
        diag,
        np.full(m, -0.5 / h**2),
        eigvals_only=True,
        select="i",
        select_range=(0, 1),
    )
    err = abs(e[1] - e[0] - gap)
    print("%.7f %.9f %.9f %.9f %.4e" % (h, *e, e[1] - e[0], err))
    assert err < prev and max(abs(e - zeros)) < 2 * h
    prev = err
print("Spacing coefficient in z^(5/3) units: %.10f" % (gap / 21 ** (2 / 3)))
print("PASS")
