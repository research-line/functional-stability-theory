"""Deterministic finite checks for the layers in the majority argument.
Use Python 3 without -O. These checks are independent of Wilson probabilities.
"""

import itertools as it
import math
import random


def torus(shape):
    d = len(shape)
    T = shape[-1]
    assert d in (2, 3) and T >= max(shape) and all(j % 4 == 0 for j in shape)
    P = math.prod(shape[:-1])
    points = list(it.product(*map(range, shape)))
    code = {v: j for j, v in enumerate(points)}

    def move(v, i):
        return v[:i] + ((v[i] + 1) % shape[i],) + v[i + 1 :]

    edges = [(code[v], code[move(v, i)]) for v in points for i in range(d)]
    squares = []
    near = [set() for _ in edges]
    for v in points:
        for i, j in it.combinations(range(d), 2):
            s = (
                code[v] * d + i,
                code[move(v, i)] * d + j,
                code[move(v, j)] * d + i,
                code[v] * d + j,
            )
            squares.append(s)
            for e in s:
                near[e].update(set(s) - {e})
    assert max(map(len, near)) <= 12
    B = {i for i, (a, b) in enumerate(edges) if i % d != d - 1 and a % T in (0, T // 2)}
    assert len(B) == 2 * (d - 1) * P

    def shift(a, delta):
        return code[
            tuple((x + y) % s for x, y, s in zip(points[a][:-1], delta, shape[:-1]))
            + (points[a][-1],)
        ]

    shifts = [
        [shift(a * T, delta) for a in range(P)] for delta in it.product(*map(range, shape[:-1]))
    ]

    def check(spins):
        occ = {i for i, (a, b) in enumerate(edges) if spins[a] != spins[b]}
        J = 0
        big = False
        while occ:
            seed = occ.pop()
            H = {seed}
            queue = [seed]
            while queue:
                m = queue.pop()
                for e in near[m]:
                    if e in occ:
                        occ.remove(e)
                        H.add(e)
                        queue.append(e)
            if H & B:
                J += len(H)
            big |= len(H) >= P
            if len(H) < P and not (H & B):
                # If only horizontal edges outside the layers occur,
                # each column has trivial contribution on the path from 0 to T/2.
                # Compare the endpoint labels by equality using an abelian lift.
                for j in range(P):
                    assert (
                        sum(
                            spins[edges[e][1]] - spins[edges[e][0]]
                            for e in range((j * T + 1) * d - 1, (j * T + T // 2 + 1) * d - 1, d)
                            if e in H
                        )
                        == 0
                    )
        for t in (0, T // 2):
            diff = max(
                sum(spins[j * T + t] != spins[k + t] for j, k in enumerate(block))
                for block in shifts
            )
            assert diff <= 3 * J
        mismatch = sum(spins[j * T] != spins[j * T + T // 2] for j in range(P))
        if not big:
            assert mismatch <= J
        if J * 16 < P and not big:
            two = []
            for t in (0, T // 2):
                counts = [spins[j * T + t] for j in range(P)]
                major = max(counts, key=counts.count)
                assert 16 * counts.count(major) > 13 * P
                two.append(major)
            assert two[0] == two[1]
        return int(big), int(mismatch > 0), int(J * 16 < P and not big)

    return points, check


def run(shape, k, total=None):
    points, check = torus(shape)
    rng = random.Random(26781)
    if total is None:
        tests = it.product(range(k), repeat=len(points))
    else:

        def patterned():
            for i in range(total):
                mode = i % 7
                cut = rng.randrange(shape[-1])
                p = rng.choice([0.001, 0.005, 0.02, 0.08, 0.2, 0.6, 1.0]) if mode >= 3 else 0

                def label(v, mode=mode, cut=cut, p=p):
                    base = (
                        0
                        if mode in (0, 3)
                        else v[0] // 2
                        if mode in (1, 4)
                        else int((v[-1] + cut) % shape[-1] < shape[-1] // 2)
                    )
                    return (base + (rng.randrange(k) if rng.random() < p else 0)) % k

                yield [label(v) for v in points]

        tests = patterned()
    totals = [0, 0, 0]
    n = 0
    for spins in tests:
        for j, c in enumerate(check(spins)):
            totals[j] += c
        n += 1
    assert n == (k ** len(points) if total is None else total)
    print(shape, "colors", k, "labelings", n, "large/unequal/certified-majority", *totals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    run((4, 4), 2)
    for shape in [(4, 12), (12, 12), (4, 4, 4), (4, 8, 12), (8, 8, 8)]:
        run(shape, 3, 300)
