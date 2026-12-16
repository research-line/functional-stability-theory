"""Small independent checks for the three-variable field variant."""

from collections import Counter
from itertools import combinations, product
from functools import reduce
from operator import xor

if not __debug__:
    raise RuntimeError("Enable assertions")


def table(d, poly):
    N = 1 << d

    def mul(x, y):
        v = 0
        while y:
            if y & 1:
                v ^= x
            x = x << 1
            if x >= N:
                x ^= poly
            y >>= 1
        return v

    L = [[mul(i, j) for j in range(N)] for i in range(N)]
    logs = {1: 0}
    k = 1
    for i in range(1, N - 1):
        k = L[k][2]
        assert k not in logs and k
        logs[k] = i
    assert L[k][2] == 1
    return L, logs, list(logs)


E, le, ex = table(9, 0x211)
H, log, exp = table(6, 0x43)
field = [0] + ex[::73]
assert len(field) == 8 and 2 not in field
assert all(E[x][1] == x and E[x][ex[-le[x]]] == 1 for x in ex)
assert all(H[x][1] == x and H[x][exp[-log[x]]] == 1 for x in exp)
assert all(x ^ y in field and E[x][y] in field for x, y in product(field, repeat=2))


def mul(x, y):
    a, b = x & 511, x >> 9
    c, d = y & 511, y >> 9
    t = E[b][d]
    return (E[a][c] ^ t) | ((E[a][d] ^ E[b][c] ^ t) << 9)


def weight(A, a, b):
    s = E[b][1 ^ E[2][a] ^ E[4][E[a][a]]]
    return s ^ (E[A][s] << 9)


def rk(rows):
    piv = {}
    for x in rows:
        while x:
            t = x.bit_length()
            if t not in piv:
                piv[t] = x
                break
            x ^= piv[t]
    return len(piv)


def spaces():
    bs = []
    for v in field:
        if rk(bs + [v]) > len(bs):
            bs.append(v)
    assert len(bs) == 3
    for j in range(3):
        As = [2 * j, 2 * j + 1]
        rows = [weight(A, a, b) for b in bs for A in As for a in field[:3]]
        assert rk(rows[:12]) == 12 and rk(rows) == 18
        yield rows[:12]


def pair(gs):
    x, y, z = gs
    mat = [
        [sum((mul(a, mul(b, c)) & 1) << j for j, c in enumerate(z)) for b in y]
        for a in x
    ]
    dist = Counter()
    for mask in range(1, 4096):
        rows = [0] * 12
        for i in range(12):
            if (mask >> i) & 1:
                rows = [a ^ b for a, b in zip(rows, mat[i])]
        dist[rk(rows)] += 1
    assert min(dist) >= 6 and sum(dist.values()) == 4095
    print("ranks 12/18, 4095 restrictions", sorted(dist.items()))


def coeff(ws):
    a = [1, 0, 0, 0]
    for w in ws:
        for i in (3, 2, 1):
            a[i] ^= mul(w, a[i - 1])
    return a[3]


def direct(ws):
    return reduce(xor, (mul(a, mul(b, c)) for a, b, c in combinations(ws, 3)), 0)


def cube(gs):
    ws = [g[i] for g in gs for i in (0, 5)]
    values = {}
    for m in range(64):
        v = [w for i, w in enumerate(ws) if (m >> i) & 1]
        values[m] = direct(v)
        assert values[m] == coeff(v)
    for m in range(64):
        ys = [
            reduce(xor, (ws[i] for i in (j, j + 1) if m >> i & 1), 0) for j in (0, 2, 4)
        ]
        test = reduce(xor, (values[m & a] for a in (0, 3, 12, 15, 48, 51, 60, 63)))
        assert test == reduce(mul, ys)
    print("direct evaluation and mixed differences", len(values))
    return ws


def lift(w, i, j):
    return reduce(
        xor,
        (exp[(i * (a % 9) + j * (a // 9)) % 63] for a in range(18) if w >> a & 1),
        0,
    )


def interpolate(ws, mask):
    got = 0
    count = 0
    for i, j in product(range(63), repeat=2):
        terms = [lift(w, i, j) for t, w in enumerate(ws) if mask >> t & 1]
        zsum = 0
        for k, z in enumerate(exp):
            factors = [1 ^ H[c][z] for c in terms]
            count += 1
            if 0 not in factors:
                zsum ^= exp[(sum(log[v] for v in factors) - 3 * k) % 63]
        U = reduce(xor, (exp[-i * a % 63] for a in range(49) if ex[a] & 1), 0)
        T = reduce(xor, (exp[-j * a % 63] for a in range(7) if a % 3 != 1), 0)
        got ^= H[zsum][H[U][T]]
    exact = coeff([w for t, w in enumerate(ws) if mask >> t & 1])
    assert count == 63**3 and got == exact & 1
    print("grid", count, "input", mask, "field output", exact, "low bit", got)
    return got


if __name__ == "__main__":
    groups = list(spaces())
    pair(groups)
    words = cube(groups)
    full = interpolate(words, 63)
    other = next(
        m
        for m in range(1, 63)
        if direct([w for t, w in enumerate(words) if m >> t & 1]) & 1 != full
    )
    assert interpolate(words, other) != full
