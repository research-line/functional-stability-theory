"""Exact planar checks of component products, supports and short segments."""

from itertools import product


def check(m, t, b):
    # Vertices numbered by time, then by position. Positive edges at 2*v+a.
    n = m * t

    def step(v, a):
        return (v + m) % n if a else v - v % m + (v + 1) % m

    ends = [(i, step(i, j)) for i in range(n) for j in (0, 1)]
    squares = [(2 * i, 2 * step(i, 0) + 1, 2 * step(i, 1), 2 * i + 1) for i in range(n)]
    adj = [set() for _ in ends]
    for sq in squares:
        for i in sq:
            adj[i].update(sq)
    tested = components = detours = segments = hits = 0
    for tail in product(range(b), repeat=n - 1):
        field = (0,) + tail
        tested += 1
        d = [(field[v] - field[u]) % b for u, v in ends]
        pending = {i for i, z in enumerate(d) if z}
        while pending:
            comp = {pending.pop()}
            todo = list(comp)
            while todo:
                e = todo.pop()
                for f in pending.intersection(adj[e]):
                    todo.append(f)
                    pending.remove(f)
                    comp.add(f)
            components += 1
            q = [x if i in comp else 0 for i, x in enumerate(d)]
            for a, c, e, f in squares:
                assert (q[a] + q[c] - q[e] - q[f]) % b == 0
            j = len(comp)
            k = len({y for i in comp for y in ends[i]})
            for h in range(1, m + 1):
                count = 0
                for v in range(n):
                    pos = v
                    z = 0
                    for _ in range(h):
                        z += q[2 * pos]
                        pos = step(pos, 0)
                    if z % b:
                        count += 1
                        if j < t:
                            assert any(
                                q[2 * (r * m + x) + 1]
                                for r in range(t)
                                for x in (v % m, pos % m)
                            )
                assert count <= min(h * j, 2 * j * j)
                segments += n
                hits += count
            for y in range(t):
                if not any(q[2 * (y * m + x)] for x in range(m)):
                    continue
                for yr in range(t):
                    if any(q[2 * (yr * m + x)] for x in range(m)):
                        continue
                    a = [
                        sum(
                            q[2 * (((yr + u) % t) * m + x) + 1]
                            for u in range((y - yr) % t)
                        )
                        % b
                        for x in range(m)
                    ]
                    assert sum(z != 0 for z in a) <= k
                    for x in range(m):
                        assert (a[(x + 1) % m] - a[x]) % b == q[2 * (y * m + x)]
                    detours += 1
    print(
        m,
        t,
        b,
        "fields modulo a common shift",
        tested,
        "components",
        components,
        "segments",
        segments,
        "hits",
        hits,
        "detours",
        detours,
    )


check(4, 4, 2)
check(3, 3, 3)
check(3, 4, 2)
