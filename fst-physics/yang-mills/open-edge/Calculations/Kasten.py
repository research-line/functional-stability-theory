"""Prüfung der Geometrie, des Ladungsschnitts und der Degeneration im freien Modell."""

from fractions import Fraction as Q
from itertools import product, combinations
from collections import Counter


def shift(u, i):
    v = list(u)
    v[i] += 1
    return tuple(v)


def box(d):
    vertices = set(product(range(d + 1), range(3), range(2)))
    edges = {
        (v, shift(v, i)) for v in vertices for i in range(3) if shift(v, i) in vertices
    }
    faces = []
    for v in vertices:
        for i, j in combinations(range(3), 2):
            a, b = shift(v, i), shift(v, j)
            c = shift(a, j)
            if c in vertices:
                faces.append(frozenset(((v, a), (v, b), (a, c), (b, c))))
    assert len(edges) == 13 * d + 7
    assert len(faces) == 9 * d + 2
    incidence = Counter(e for p in faces for e in p)
    assert set(incidence) == edges and max(incidence.values()) <= 4

    def T(p):
        return frozenset(e for e in p if e[0][0] == e[1][0])

    assert all(T(p) for p in faces)
    assert len(set(map(T, faces))) == len(faces)

    def key(e):
        return (e[0][0] != e[1][0], e[0][0])

    allkeys = Counter(map(key, edges))
    assert max(allkeys.values()) <= 7
    for i in range(d):
        for j, k in product(range(3), range(2)):
            e = ((i, j, k), (i + 1, j, k))
            assert incidence[e] == 2 + (j == 1)
    pairs = Counter()
    byedge = {e: [] for e in edges}
    for p in faces:
        for e in p:
            byedge[e].append(p)
    for p in faces:
        for q in set().union(*(set(byedge[e]) for e in p)):
            if p != q:
                assert T(p ^ q)
            pairs.update(set(map(key, p | q)))
    assert max(pairs.values()) <= 2 * 7 * 4 * 13
    graph = {v: [] for v in vertices}
    for a, b in edges:
        graph[a].append(b)
        graph[b].append(a)
    for begin in (0, 1):
        steps = (
            [(i, 0, 0) for i in range(begin + 1)]
            + [(i, 1, 0) for i in range(begin, d + 1)]
            + [(d, 0, 0)]
        )
        assert all(b in graph[a] for a, b in zip(steps, steps[1:]))
        assert len(steps) == len(set(steps)) == d + 3
        assert (
            sum(incidence[(a, b)] for a, b in zip(steps, steps[1:]) if a[0] != b[0])
            == 3 * d - begin
        )
    if d <= 8:
        start = (0, 0, 0)
        end = (d, 0, 0)
        paths = Counter()

        def walk(v, seen):
            i, j, k = v
            if len(seen) - 1 + (d - i) + j + k > d + 2:
                return
            if v == end:
                paths[len(seen) - 1] += 1
            else:
                for w in graph[v]:
                    if w not in seen:
                        walk(w, seen | {w})

        walk(start, {start})
        assert paths == {d: 1, d + 2: d * (d + 1)}
    return max(pairs.values())


cases = list(range(2, 106)) + [200, 500, 1000]
print(
    "Kästen",
    len(cases),
    "größte Länge",
    max(cases),
    "Inzidenzen je Einheit",
    max(map(box, cases)),
)
print("Kürzeste und um zwei längere Wege vollständig geprüft für 2 bis 8")
u = Q(1, 4)
f = -u / Q(3, 2) - (1 - u) / Q(7, 2)
assert f == -Q(8, 21) and f + Q(1, 3) == -Q(1, 21)
crit = -Q(3, 2) / (f + Q(1, 3))
assert crit == Q(63, 2) and crit / 16 == Q(63, 32)
print("Gleichflächenwert", f, "Korrektur", f + Q(1, 3), "dz²", crit, "d/g⁸", crit / 16)
print("PASS")
