"""Greedy alternating intervals and an exchangeable moment example."""

from fractions import Fraction as Q
from itertools import product
from math import comb, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def ends(weights, start, step):
    roots = []
    running = 0
    side = start
    for i, (a, b) in enumerate(weights):
        running += a if side == 1 else b
        if running >= step:
            roots.append(i)
            running = 0
            side *= -1
    return roots


def audit(w, start, step):
    roots = ends(w, start, step)
    side = start
    loss = 0
    last = -1
    for i in [*roots, len(w)]:
        k = int(side < 0)
        small = sum(pair[k] for pair in w[last + 1 : i])
        assert small < step
        if i < len(w):
            assert small + w[i][k] >= step
        loss += small
        side *= -1
        last = i
    # The worst case is a nonzero factor at each crossed threshold.
    direct = 0
    for i, pair in enumerate(w):
        p = start * prod((j > i) - (j < i) for j in roots)
        for k, sign in enumerate((1, -1)):
            if sign * p > 0:
                direct += pair[k]
    assert direct == loss < (1 + len(roots)) * step
    return len(roots)


def intervals():
    atoms = [(0, 0), (1, 0), (0, 1), (2, 1), (2, 4)]
    histogram = [0] * 6
    for w in product(atoms, repeat=5):
        for start, step in product([1, -1], [1, 2, 3, 5]):
            histogram[audit(w, start, step)] += 1
    assert min(histogram)
    print("weighted lists", sum(histogram), "interval counts", histogram)


def moments():
    seen = 0
    for h in range(1, 65):
        nodes = [0, 1] + [4 * j * j for j in range(1, h + 1)]
        magnitudes = [Q(1, prod(abs(x - y) for y in nodes if y != x)) for x in nodes]
        for j in range(1, h + 1):
            bound = Q(2, 4 * j * j - 1)
            assert magnitudes[1 + j] / magnitudes[0] <= bound
        probs = [a / sum(magnitudes) for a in magnitudes]
        signed = [a if i % 2 else -a for i, a in enumerate(probs)]
        assert probs[0] > Q(1, 4)
        assert sum(probs[2::2]) == Q(1, 2) - probs[0]
        for j in range(h + 1):
            assert not sum(c * x**j for x, c in zip(nodes, signed))
            seen += 1
        if h <= 2:
            # Account for every fixed pattern on the first h coordinates.
            for word in product((0, 1), repeat=h):
                bits = sum(word)
                s = nodes[-1]
                moment = sum(
                    a * Q(comb(s - h, x - bits), comb(s, x))
                    for x, a in zip(nodes, signed)
                    if x >= bits
                )
                assert moment == 0
    print("moment equalities", seen, "levels 1 through 64, error below 1/4")


if __name__ == "__main__":
    intervals()
    moments()
