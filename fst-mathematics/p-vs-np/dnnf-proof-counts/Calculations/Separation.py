"""Positive separation after skipping strips and walks with copied vertices."""

from fractions import Fraction as Q
from itertools import product
from random import Random

from Walks import graph, parity

if not __debug__:
    raise RuntimeError("Enable assertions")


def separated():
    levels = (12, 14, 23, 24)
    rho = Q(1, 5)
    atoms = [(0, 0), (0, 1), (2, 0), (4, 1), (2, 4), (3, 3)]
    tests = skips = 0
    for marks in product(atoms, repeat=4):
        for start, bound in product([1, -1], [1, 2, 4]):
            roots = []
            side = start
            running = 0
            limit = 0
            for z, pair in zip(levels, marks):
                if z <= limit:
                    continue
                running += pair[int(side < 0)]
                if running >= bound:
                    roots.append(z)
                    limit = (1 + rho) * z
                    running = 0
                    side *= -1
            prev = 0
            for j, b in enumerate(roots):
                assert b > (1 + rho) * prev
                k = int(start * (-1) ** j < 0)
                mass = sum(
                    a[k] for z, a in zip(levels, marks) if (1 + rho) * prev < z <= b
                )
                assert mass >= bound
                prev = b
            loss = 0
            for z, pair in zip(levels, marks):
                if z in roots:
                    continue
                inside = [b for b in roots if b < z <= (1 + rho) * b]
                if inside:
                    assert len(inside) == 1
                    b = inside[0]
                    for a in range(z + 1):
                        val = min(Q(a, b), 1) + min(Q(z - a, b), 1)
                        assert 1 <= val <= 1 + rho
                    skips += int(sum(pair) > 0)
                    continue
                index = sum(b < z for b in roots)
                loss += pair[int(start * (-1) ** index < 0)]
            assert loss < (1 + len(roots)) * bound
            tests += 1
    assert skips
    print("separation cases", tests, "skipped occupied levels", skips)


def walks(b, p):
    moves = graph(b)
    seq = [tuple(w for w, count in row.items() for _ in range(count)) for row in moves]
    n = len(moves)
    copies = 8**p
    paths = [[v] for v in range(n)]
    for _ in range(p):
        paths = [[w for y in row for w in seq[y]] for row in paths]
    adjacent = [set(row) for row in paths]
    # Enumerate distinct endpoints by the opposite direction.
    out = [sorted(w for w in range(n) if v in adjacent[w]) for v in range(n)]
    assert all(set(w) == a for w, a in zip(out, adjacent))
    assert all(len(row) == copies for row in paths)
    rng = Random(21890 + 2 * b + p)
    # Each Python integer is a vector of 48 independent test positions.
    layers = [
        [[rng.getrandbits(48) for _ in range(copies)] for _ in range(n)]
        for _ in range(3)
    ]
    state = layers[0]
    for layer in layers[1:]:
        pooled = [parity(row) for row in state]
        new = []
        for v, row in enumerate(paths):
            value = parity(
                pooled[w] if w not in row[:i] else 0 for i, w in enumerate(row)
            )
            new.append([x & value for x in layer[v]])
        state = new
    actual = parity(x for row in state for x in row)
    direct = count = 0
    for u in range(n):
        for v in out[u]:
            for w in out[v]:
                count += copies**3
                for a in layers[0][u]:
                    for b1 in layers[1][v]:
                        ab = a & b1
                        for z in layers[2][w]:
                            direct ^= ab & z
    assert actual == direct and direct
    print(
        "torus",
        b,
        "power",
        p,
        "copies",
        copies,
        "tuples",
        count,
        "odd outputs",
        direct.bit_count(),
    )


if __name__ == "__main__":
    separated()
    for b0, p0 in product((2, 3), (1, 2)):
        walks(b0, p0)
