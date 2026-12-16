"""Oriented seams in two finite matrix subgroups. No gauge-theory sampling."""

from itertools import combinations, product


def check(n, shape, seed):
    # z^c X^a Z^b in SU(n), n odd, ZX=zXZ, z a primitive n-th root.
    pts = list(product(*(range(k) for k in shape)))
    dims = list(range(len(shape)))
    seam = (0, 0, 1)

    def mul(g, h):
        a, b, c = g
        x, y, z = h
        return (a + x) % n, (b + y) % n, (c + z + b * x) % n

    def inv(g):
        a, b, c = g
        return -a % n, -b % n, (a * b - c) % n

    def shift(v, i):
        return v[:i] + ((v[i] + 1) % shape[i],) + v[i + 1 :]

    def flux(u, v, i, j, reverse=False):
        a = mul(u[v, i], u[shift(v, i), j])
        b = mul(u[v, j], u[shift(v, j), i])
        w = mul(a, inv(b))
        if (i, j) == (0, 1) and v[:2] == (shape[0] - 1, shape[1] - 1):
            w = mul(seam if reverse else inv(seam), w)
        return w

    def step(u):
        out = {}
        for v in pts:
            for j in dims:
                y = u[shift(v, 1), j]
                if j == 0 and v[:2] == (shape[0] - 1, shape[1] - 1):
                    y = mul(seam, y)
                out[v, j] = y
        return out

    def draw():
        nonlocal seed
        seed = (48271 * seed) % 2147483647
        return seed % n

    u0 = {(v, j): (draw(), draw(), draw()) for v in pts for j in dims}
    u = u0
    tested = wrong = 0
    for _ in range(shape[1]):
        p = step(u)
        for v in pts:
            v1 = shift(v, 1)
            for i, j in combinations(dims, 2):
                assert flux(p, v, i, j) == flux(u, v1, i, j)
                tested += 1
                wrong += flux(p, v, i, j, True) != flux(u, v1, i, j, True)
        u = p
    for v in pts:
        for j in dims:
            x = u0[v, j]
            assert u[v, j] == (mul(seam, x) if j == 0 and v[0] == shape[0] - 1 else x)
    assert wrong > 0
    return tested, wrong


for n in (3, 5):
    for shape in ((4, 8, 4), (4, 8, 5, 4)):
        rows = [check(n, shape, r) for r in (3, 7, 811, 2026)]
        print(
            "SU",
            n,
            shape,
            "squares",
            sum(t for t, w in rows),
            "opposite convention fails",
            sum(w for t, w in rows),
        )
