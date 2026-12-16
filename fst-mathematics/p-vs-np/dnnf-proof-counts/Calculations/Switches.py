"""Exact tests of signed witnesses, including equal scores on both sides."""

from fractions import Fraction as Q
from itertools import product
from math import prod

from Walks import catalogue, graph

if not __debug__:
    raise RuntimeError("Enable assertions")


def cheb(t, x):
    u, v = 1, x
    for _ in range(t):
        u, v = v, 2 * x * v - u
    return u


def greedy(history, first):
    seq = []
    need = first
    for j, labels in enumerate(history):
        if need in labels:
            seq.append(j)
            need = -need
    return tuple(seq)


def longest(history, first):
    def dp(i, need):
        if i == len(history):
            return 0
        skip = dp(i + 1, need)
        if need in history[i]:
            return max(skip, 1 + dp(i + 1, -need))
        return skip

    return dp(0, first)


def clipped(parts, b):
    return sum(min(Q(a, b), 1) for a in parts)


def check(A, t, z, roots, signs):
    eta = Q(1, cheb(t, Q(A + 1, A - 1)))
    for parts in ((z,), (z / 3, 2 * z / 3), (0, z / 4, z / 4, z / 2)):
        assert sum(parts) == z
        W = 2 * A * clipped(parts, 2 * A)
        R = eta * cheb(t, (A + 1 - 2 * W) / (A - 1))
        value = 1 - R * prod(1 - clipped(parts, b) for b in roots)
        if z == 0:
            assert value == 0
        elif z <= A:
            assert abs(value - 1) <= eta
        else:
            assert all(sign * value >= sign for sign in signs)


def switches():
    A = 4
    levels = (Q(17, 4), Q(5), Q(8), Q(31), Q(2**80), Q(2**160))
    alphabet = ((), (-1,), (1,), (-1, 1))
    seen = 0
    for t in (3, 4):
        patterns = set()
        for history in product(alphabet, repeat=len(levels)):
            seq = greedy(history, (-1) ** t)
            assert len(seq) == longest(history, (-1) ** t)
            roots = tuple(levels[i] for i in seq)
            if roots not in patterns:
                for z in (Q(0), Q(1), Q(11, 6), Q(4)):
                    check(A, t, z, roots, ())
                patterns.add(roots)
            for z, signs in zip(levels, history):
                if signs:
                    check(A, t, z, roots, signs)
            seen += 1
        assert len(patterns) == 64
    for a in range(1, 34):
        for t in (a, a + 1):
            for z in (*range(a + 5), 2**80):
                W = min(z, a + 2)
                rem = prod(1 - Q(W, i) for i in range(1, t + 1))
                if not z:
                    assert rem == 1
                elif z <= a:
                    assert rem == 0
                else:
                    assert (-1) ** t * rem >= 0
    print("ordered labellings with prescribed start", seen)


def local_blocks():
    # A product with arbitrarily many local factors defeats the intended bound.
    masks = [
        sum(1 << (4 * i + v) for i, v in enumerate(p)) for p in catalogue(graph(2), 3)
    ]
    groups = [masks[j : j + 2] for j in range(0, len(masks), 2)]
    assert all((a | b).bit_count() <= 8 for a, b in groups)
    frequencies = {}
    for x in range(1 << 12):
        direct = sum(x & e == e for e in masks) % 2
        pattern = tuple(sum(x & e == e for e in block) % 2 for block in groups)
        assert direct == sum(pattern) % 2
        frequencies[pattern] = frequencies.get(pattern, 0) + 1
    print(
        "blocks",
        len(groups),
        "patterns",
        len(frequencies),
        "even inputs",
        sum(v for a, v in frequencies.items() if not sum(a) % 2),
    )


if __name__ == "__main__":
    switches()
    local_blocks()
