"""Rank-one trace tables for an unsmoothed circuit with shared gates."""

from collections import Counter
from functools import lru_cache
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")

# Main inputs 0..5, auxiliary input 6.
# A test is a pair (input, required bit). Repeated wires have separate slots.
NET = {
    "one": True,
    "two": ("or", "one", "one"),
    "four": ("and", "two", "two"),
    "p": ("or", (0, 0), (1, 1), (6, 1)),
    "r": ("and", (2, 0), "p"),
    "s": ("and", (3, 1), (4, 1)),
    "u": ("and", (5, 0), "s"),
    "left": ("and", "r", "u"),
    "skip": ("or", "left", (1, 0), "p", "left"),
    "right": ("and", "four", "skip"),
    "v": ("and", (3, 0), (4, 1)),
    "other": ("and", "r", "v"),
    "top": ("or", "right", "other", (3, 0), "one"),
}
MAIN = frozenset(range(6))
ALL = MAIN | {6}


@lru_cache(None)
def scope(g):
    if isinstance(g, tuple):
        return frozenset([g[0]])
    if g == "one":
        return frozenset()
    op, *kids = NET[g]
    vs = [scope(t) for t in kids]
    if op == "and":
        assert len(vs) == 2 and not vs[0] & vs[1]
    return frozenset().union(*vs)


def span(g):
    return len(scope(g) & MAIN)


def traces(g, x):
    if isinstance(g, tuple):
        if (x >> g[0]) & 1 == g[1]:
            yield ()
        return
    if g == "one":
        yield ()
        return
    op, *kids = NET[g]
    if op == "or":
        for i, t in enumerate(kids):
            for proof in traces(t, x):
                yield (i, proof)
        return
    yield from product(*(traces(t, x) for t in kids))


def locate(g, proof):
    if span(g) <= 4:
        return ("root", 0), g, g
    while True:
        op, *kids = NET[g]
        if op == "or":
            i, proof = proof
        else:
            i = max(range(len(kids)), key=lambda a: span(kids[a]))
            proof = proof[i]
        t = kids[i]
        if span(t) <= 4:
            return (g, i), g, t
        g = t


def side(edge, parent, child):
    s = set(scope(child))
    available = ALL if edge[0] == "root" else scope(parent)
    for i in sorted(available & MAIN):
        if len(s & MAIN) >= 2:
            break
        s.add(i)
    assert 2 <= len(s & MAIN) <= 4
    if edge[0] != "root" and NET[parent][0] == "and":
        assert s == scope(child)
    return sum(1 << i for i in s)


def count(g, x):
    if isinstance(g, tuple):
        return int(((x >> g[0]) & 1) == g[1])
    if g == "one":
        return 1
    op, *kids = NET[g]
    z = [count(v, x) for v in kids]
    return sum(z) if op == "or" else z[0] * z[1]


def rank_one(table, mask):
    b = max(range(len(table)), key=table.__getitem__)
    assert table[b] > 0
    for i, t in enumerate(table):
        left = table[(i & mask) | (b & ~mask)]
        right = table[(b & mask) | (i & ~mask)]
        assert t * table[b] == left * right


def run(root):
    stops = {}
    records = []
    for x in range(128):
        record = Counter()
        for proof in traces(root, x):
            edge, parent, child = locate(root, proof)
            mask = side(edge, parent, child)
            assert stops.setdefault(edge, mask) == mask
            record[edge] += 1
        assert sum(record.values()) == count(root, x)
        records.append(record)
    total = sum(sum(c.values()) for c in records)
    for edge, mask in stops.items():
        table = [c[edge] for c in records]
        projected = [table[i] + table[i + 64] for i in range(64)]
        rank_one(table, mask)
        rank_one(projected, mask & 63)
    assert total == sum(count(root, x) + count(root, x + 64) for x in range(64))
    print(
        "traces",
        root,
        total,
        "products",
        len(stops),
        "distinct counts",
        len({sum(c.values()) for c in records}),
    )


if __name__ == "__main__":
    for name in ("top", "skip", "p", "one", "other"):
        run(name)
    z = 2
    for _ in range(16):
        z *= z
    assert z == 1 << (1 << 16)
    assert all(bool(z * count("p", x)) == bool(count("p", x)) for x in range(128))
    print("constant multiplier, bit length", z.bit_length())
