"""Exact forward and inverse additive transforms in a polynomial basis."""

from random import Random

from Rational import binary

if not __debug__:
    raise RuntimeError("Enable assertions")


J = binary((1 << 10) | 9)


def vanishing(i, s):
    p = 1
    for v in range(1 << i):
        p = J[p][v ^ s]
    return p


unit = [vanishing(i, 1 << i) for i in range(10)]
inv = [J[u].index(1) for u in unit]


def coefficients(i):
    # Stream all paths through the additive recurrence.
    row = [0] * (i + 1)
    for path in range(1 << i):
        v = 1
        e = 0
        for j in range(i):
            if (path >> j) & 1:
                v = J[v][v]
                e += 1
            else:
                v = J[v][unit[j]]
        row[e] ^= v
    assert row[-1] == 1
    return [(1 << j, a) for j, a in enumerate(row) if a]


polys = list(map(coefficients, range(10)))


def split(poly, i):
    h = 1 << i
    rem = list(poly)
    quo = [0] * h
    for j in range(2):
        top = rem[h:]
        for k, v in enumerate(top):
            if v:
                quo[k] ^= v
                for e, a in polys[i]:
                    rem[k + e] ^= J[v][a]
        assert not any(rem[h + (h // 2 if not j else 0) :])
    return rem[:h], quo


def evaluate(poly, s=0):
    if len(poly) == 1:
        return poly
    i = len(poly).bit_length() - 2
    b, c = split(poly, i)
    out = []
    for z in [s, s ^ (1 << i)]:
        w = vanishing(i, z)
        out.extend(evaluate([x ^ J[y][w] for x, y in zip(b, c)], z))
    return out


def interpolate(values, s=0):
    if len(values) == 1:
        return values
    i = len(values).bit_length() - 2
    h = 1 << i
    left = interpolate(values[:h], s)
    right = interpolate(values[h:], s ^ h)
    w = vanishing(i, s)
    c = [J[x ^ y][inv[i]] for x, y in zip(left, right)]
    p = [x ^ J[z][w] for x, z in zip(left, c)] + [0] * h
    for k, z in enumerate(c):
        for e, a in polys[i]:
            p[k + e] ^= J[z][a]
    return p


def plain(poly, x):
    s = 0
    for a in reversed(poly):
        s = J[s][x] ^ a
    return s


def convolve(A, B, n):
    out = [0] * n
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            out[i + j] ^= a & b
    return out


def check():
    rng = Random(76589724)
    for i in range(10):
        p = [0] * ((1 << i) + 1)
        for e, a in polys[i]:
            p[e] = a
        for s in range(len(J)):
            assert plain(p, s) == vanishing(i, s)
    checked = 0
    for i in range(11):
        n = 1 << i
        p = [rng.randrange(1024) for _ in range(n)]
        ev = evaluate(p)
        assert [plain(p, j) for j in range(n)] == ev
        assert interpolate(ev) == p
        a = [rng.getrandbits(1) for _ in range(n // 2 + 1)]
        b = [rng.getrandbits(1) for _ in range(n - n // 2)]
        va = evaluate(a + [0] * (n - len(a)))
        vb = evaluate(b + [0] * (n - len(b)))
        conv = interpolate([J[x][y] for x, y in zip(va, vb)])
        assert conv == convolve(a, b, n)
        checked += n
    print(
        "path checks",
        len(J) * 10,
        "grid values",
        checked,
        "coefficients restored",
        checked,
        "binary convolution entries",
        checked,
    )


if __name__ == "__main__":
    check()
