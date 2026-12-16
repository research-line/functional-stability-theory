"""Joint choices of missing layers, and exact three-party box tests."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import prod

from Walks import catalogue, graph

if not __debug__:
    raise RuntimeError("Enable assertions")


def choice():
    h, d = 2, 3
    table = catalogue(graph(h), d)
    edges = [sum(1 << (4 * i + v) for i, v in enumerate(p)) for p in table]
    assert len(set(edges)) == len(edges) == 36
    mass = list(table.values())
    conflict = [
        sum(
            1 << j
            for j, b in enumerate(edges)
            if any((e & a) and (e & b) for e in edges)
        )
        for a in edges
    ]
    plans = []
    for S in combinations(range(12), 4):
        mask = sum(1 << x for x in S)
        plans.append(
            tuple(
                sum(1 << j for j, e in enumerate(edges) if e & mask & (15 << (4 * i)))
                for i in range(d)
            )
        )
    assert len(set(plans)) == len(plans) == 495
    cache = {0: 0}

    def weight(x):
        if x not in cache:
            top = x.bit_length() - 1
            cache[x] = mass[top] + weight(x ^ (1 << top))
        return cache[x]

    hist = Counter()
    best_min = sum(mass)
    for left, right in combinations_with_replacement(plans, 2):
        hit = (left[0] | left[1] | left[2]) & (right[0] | right[1] | right[2])
        weights = [(weight(a & b), a & b) for a, b in product(left, right)]
        best, keep = max(weights)
        assert weight(hit) <= sum(w for w, _ in weights) <= 9 * best
        best_min = min(best, best_min)
        vertices = 0
        picked = set()
        while keep:
            j = keep.bit_length() - 1
            assert not (vertices & edges[j])
            vertices |= edges[j]
            picked.add(edges[j])
            keep &= ~conflict[j]
        assert {e for e in edges if e & vertices == e} == picked
        hist[len(picked)] += 1
    assert sum(hist.values()) == 122760
    print(
        "pairs",
        sum(hist.values()),
        "minimum best labelled mass",
        best_min,
        "out of",
        sum(mass),
        "induced",
        sorted(hist.items()),
    )


def bit_masses(params):
    return {
        x: prod(b if v else 4 - b for v, b in zip(x, params))
        for x in product((0, 1), repeat=len(params))
    }


def box(params):
    mass = bit_masses(params)
    total = sum(mass.values())
    assert total == 4**3
    parity = {x: (-1) ** prod(x) for x in mass}
    delta = [2 * b * (4 - b) for b in params]
    bound = 16**3 - 2 * prod(delta)
    best = 0
    for A, B, C in product(range(16), repeat=3):
        value = sum(
            weight
            * parity[x, y, z]
            * (-1)
            ** (((A >> (2 * y + z)) ^ (B >> (2 * x + z)) ^ (C >> (2 * x + y))) & 1)
            for (x, y, z), weight in mass.items()
        )
        assert value**8 * 16**3 <= bound * total**8
        best = max(best, abs(value))
    twice = bit_masses(params + params)
    pairs = 0
    for x, y in product(twice, repeat=2):
        val = 1
        for choices in product((x, y), repeat=3):
            val *= (-1) ** sum(
                prod(v[i + j] for i, v in enumerate(choices)) for j in (0, 3)
            )
        pairs += val * twice[x] * twice[y]
    assert pairs == bound**2
    print(
        "box",
        params,
        "4096 products, max",
        Fraction(best, total),
        "two-row box power",
        Fraction(pairs, sum(twice.values()) ** 2),
    )


if __name__ == "__main__":
    choice()
    for example in ((2, 2, 2), (1, 2, 3), (3, 3, 3)):
        box(example)
