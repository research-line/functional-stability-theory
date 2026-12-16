"""Sparse large torus: interaction between an actual interface and small islands."""

import runpy

# The clipping primitives are loaded together with their stand-alone checks.
from contextlib import redirect_stdout
from io import StringIO
from itertools import pairwise
from pathlib import Path

with redirect_stdout(StringIO()):
    lib = runpy.run_path(str(Path(__file__).with_name("Clipping.py")))
power, run, flip = (lib[name] for name in ("power", "run", "flip"))

k = 2**29
M = 8 * k
r0 = power(1)


def distance(x, y):
    return min((x - y) % M, (y - x) % M)


def cluster(walls, spots, reverse):
    # All sites in both columns at each wall are marked. First merge
    # adjacent sites within each column pair. Their union then merges.
    assert 20 * power(2 * M) > M
    groups = [
        {(x, 0), ((x - 1) % M, 0), ((x + 1) % M, 0), (x, 1), (x, M - 1)} for x in spots
    ]
    assert sum(map(len, groups)) == len(set().union(*groups))
    if reverse:
        groups.reverse()
    long = set()
    while True:
        candidates = []
        for i, g in enumerate(groups):
            bound = 20 * power(len(g))
            if min(distance(x, w) for x, t in g for w in walls) <= bound or (
                long
                and min(
                    max(distance(x, y), distance(t, s)) for x, t in g for y, s in long
                )
                <= bound
            ):
                candidates.append((i, -1))
            for j, h in enumerate(groups[:i]):
                bound = 20 * power(min(len(g), len(h)))
                if (
                    min(max(distance(x, y), distance(t, s)) for x, t in g for y, s in h)
                    <= bound
                ):
                    candidates.append((i, j))
        if not candidates:
            return groups, long
        i, j = candidates[-1] if reverse else candidates[0]
        g = groups.pop(i)
        if j < 0:
            long.update(g)
        else:
            groups[j].update(g)


def row(w, spots):
    # The second jump, at 2*k, lies outside the block.
    cuts = sorted({0, w, k} | {y for x in spots for y in (x, x + 1) if 0 < y < k})
    return [(x, y, int((x >= w) ^ (x in spots))) for x, y in pairwise(cuts)]


count = active = away = removals = 0
for w in (k // 3, 5 * k // 11, 3 * k // 5):
    walls = (w - 1, w, 2 * k - 1, 2 * k)
    spots = {
        0,
        M - 1000000,
        k // 12,
        k // 12 + 1500000,
        w - 1000,
        w + 2 * 10**6,
        w + 3 * 10**6,
        4 * k // 5,
        9 * k // 10,
        k - 1,
    }
    for rev in (False, True):
        short, joined = cluster(walls, sorted(spots), rev)
        assert all(power(len(c)) <= k for c in short)
        assert {len(c) for c in short} >= {5, 10} and len(joined) > 0
        data = row(w, spots)
        base = run(k, data)
        current = spots.copy()
        for c in sorted(short, key=len):
            current -= {x for x, t in c if t == 0}
            assert run(k, row(w, current)) == base
            removals += 1
        sites = {x for x in spots if x < k}
        sites |= {i * k // 101 for i in range(101)}
        sites |= {w + e for e in range(-120, 121)}
        sites |= {(w + sgn * (1 << j)) % k for j in range(29) for sgn in (1, -1)}
        for x in sorted(sites):
            changed = run(k, flip(data, x)) != base
            far = (
                min(
                    [distance(x, v) for v in walls]
                    + [max(distance(x, y), distance(0, t)) for y, t in joined]
                )
                > 2 * r0
            )
            assert not (far and changed)
            count += 1
            active += changed
            away += far
assert active > 0 and away > 0
print("row length", k, "torus side", M, "verified erasures", removals)
print(
    "tests", count, "large-set exterior", away, "altered", active, "altered outside", 0
)
