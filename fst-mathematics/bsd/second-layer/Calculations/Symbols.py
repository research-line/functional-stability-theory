"""Verify the projective modular-symbol line, then form three integer determinants.
Run normally, with assertions enabled, from the package directory.
Adapted from L. Geiger's projective modular-symbol check. See README.
"""

from pathlib import Path
from math import gcd
from array import array
from collections import Counter
import sys

if not __debug__:
    sys.exit("Enable assertions")

MODELS = {
    2724: (0, -1, 0, -149, 753),
}


def trace(coeff, q):
    a1, a2, a3, a4, a6 = coeff
    if q == 2:
        return q - sum(
            (y * y + (a1 * x + a3) * y - (x**3 + a2 * x * x + a4 * x + a6)) % q == 0
            for x in range(q)
            for y in range(q)
        )
    sq = {a * a % q for a in range(q)}
    counts = Counter(
        ((a1 * x + a3) ** 2 + 4 * (x**3 + a2 * x * x + a4 * x + a6)) % q for x in range(q)
    )
    return sum(c * ((v not in sq) - (v in sq)) for v, c in counts.items() if v)


def lift(c, d, N):
    if c == 0:
        assert d == 1
        return 1, 0, 0, 1
    while gcd(c, d) != 1:
        d += N
    a = pow(d, -1, c)
    b = (a * d - 1) // c
    assert a * d - b * c == 1
    return a, b, c, d


def check(N):
    from hashlib import sha256
    from math import comb

    f = Path(__file__).with_name("Manin2724.txt")
    assert (
        sha256(f.read_bytes()).hexdigest()
        == "510ecd2a7990bca0c7a9444c4c76174822c873b8692e2763e54e62df0bb820a5"
    )
    f = f.read_text().splitlines()
    n, scale, rows = map(int, f[0].split())
    assert n == N and scale > 0 and scale % 5 and rows == len(f) - 1
    pairs, vals = [], []
    units = [a for a in range(N) if gcd(a, N) == 1]
    add = array("i", [-1]) * (N * N)
    for i, line in enumerate(f[1:]):
        c, d, z = map(int, line.split())
        assert 0 <= c < N and 0 <= d < N and gcd(c, d, N) == 1
        pairs.append((c, d))
        vals.append(z)
        for k in units:
            idx = (k * c % N) * N + k * d % N
            assert add[idx] < 0
            add[idx] = i
    # Inclusion-exclusion using the given prime divisors.
    s = N
    for p in [2, 3, 227]:
        s = s // p * (p + 1)
    assert rows == s and any(vals) and (len(units) * rows == N * N - add.count(-1))

    def pos(c, d):
        k = add[(c % N) * N + d % N]
        assert k >= 0
        return k

    def symbol(a, n):
        if not n:
            return []
        den = abs(n)
        u = gcd(a, den)
        top = (a // u) % (den // u)
        den //= u
        out = [pos(1, 0)]
        c, d = 0, 1
        while top:
            q, r = divmod(den, top)
            den, top = top, r
            c, d = d, c + q * d
            out.append(pos(d, c))
        return out

    mod = 1009
    assert all(mod % q for q in range(2, 32))
    piv = {}
    total = 0

    def eqn(row):
        nonlocal total
        total += 1
        assert sum(vals[k] * v for k, v in row.items()) == 0, (total, row)
        if len(piv) == rows - 1:
            return
        r = {k: v % mod for k, v in row.items() if v % mod}
        while r:
            key = max(r)
            c = r.pop(key)
            if key not in piv:
                inv = pow(c, -1, mod)
                piv[key] = [(k, v * inv % mod) for k, v in r.items()]
                return
            for k, v in piv[key]:
                z = (r.get(k, 0) - c * v) % mod
                if z:
                    r[k] = z
                else:
                    r.pop(k, None)

    print("level", N, "variables", rows)
    for i, (c, d) in enumerate(pairs):
        plus = Counter([i])
        plus[pos(-c, d)] -= 1
        eqn(plus)
        eqn(Counter([i, pos(d, c)]))
        eqn(Counter([i, pos(d, -c - d), pos(-c - d, c)]))
    print("after symmetry and Manin relations", rows - len(piv))
    for ell in [2, 3, 5, 7, 11, 13, 17, 19, 23]:
        if N % ell == 0:
            continue
        ap = trace(MODELS[N], ell)
        for i, (c0, d0) in enumerate(pairs):
            a, b, c, d = lift(c0, d0, N)
            z = Counter({i: -ap})
            z.update(symbol(ell * a, c))
            z.subtract(symbol(ell * b, d))
            for r in range(ell):
                z.update(symbol(a + r * c, ell * c))
                z.subtract(symbol(b + r * d, ell * d))
            eqn(z)
        print("T", ell, "a", ap, "remaining", rows - len(piv), "rows checked", total)
        if len(piv) == rows - 1:
            break
    assert len(piv) == rows - 1 and rows == 5472 and scale == 2
    print("rank modulo 1009", len(piv), "coordinates of origin", vals[pos(1, 0)], "/", scale)

    def val(a, m):
        return sum(vals[k] for k in symbol(a, m))

    assert val(0, 1) == 0 and val(1, 49) == val(27, 49) == -1
    for p in (5, 7, 11):
        N0 = p * p
        C = [0] * p
        for a in range(1, N0):
            if a % p == 0:
                continue
            j = ((1 - pow(a, p - 1, N0)) // p) % p
            t = val(a, N0)
            assert t == val(N0 - a, N0)
            C[j] += t
        assert sum(C) == 0 and all(x % 2 == 0 for x in C)
        C = [x // 2 for x in C]
        c = [sum(comb(j, k) * v for j, v in enumerate(C)) % p for k in range(3)]
        assert c == [0, 0, {5: 1, 7: 4, 11: 8}[p]]
        F = [[-C[-i - 1] + C[(j - i) % p] for i in range(p - 1)] for j in range(p - 1)]
        from flint import fmpz_mat

        t = int(fmpz_mat(F).det())
        assert t == {5: 25, 7: 49, 11: 352**2}[p]
        print("p", p, "row", C, "moments", c, "norm", t)


if __name__ == "__main__":
    for N in MODELS:
        check(N)
