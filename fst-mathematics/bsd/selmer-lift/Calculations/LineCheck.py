"""Verify the projective modular-symbol line, using only Python's standard library.
Run normally, with assertions enabled, from the directory of the two tables.
"""
from pathlib import Path
from math import gcd, comb
from array import array
from collections import Counter
import sys
if not __debug__:
    sys.exit("Enable assertions")

MODELS = {
    1246: (1, 1, 0, -10688904, -13455247360),
    2724: (0, -1, 0, -149, 753),
}


def trace(coeff, q):
    a1, a2, a3, a4, a6 = coeff
    if q == 2:
        return q - sum(
            (y*y + (a1*x+a3)*y - (x**3+a2*x*x+a4*x+a6)) % q == 0
            for x in range(q) for y in range(q)
        )
    sq = {a*a % q for a in range(q)}
    counts = Counter(((a1*x+a3)**2+4*(x**3+a2*x*x+a4*x+a6)) % q for x in range(q))
    return sum(c * ((v not in sq) - (v in sq)) for v, c in counts.items() if v)


def lift(c, d, N):
    if c == 0:
        assert d == 1
        return 1, 0, 0, 1
    while gcd(c, d) != 1:
        d += N
    a = pow(d, -1, c)
    b = (a*d-1)//c
    assert a*d-b*c == 1
    return a, b, c, d


def check(N):
    f = Path(f"Manin{N}.txt").read_text().splitlines()
    n, scale, rows = map(int, f[0].split())
    assert n == N and scale > 0 and scale % 5 and rows == len(f)-1
    pairs, vals = [], []
    units = [a for a in range(N) if gcd(a, N) == 1]
    add = array('i', [-1]) * (N*N)
    for i, line in enumerate(f[1:]):
        c, d, z = map(int, line.split())
        assert 0 <= c < N and 0 <= d < N and gcd(c, d, N) == 1
        pairs.append((c, d))
        vals.append(z)
        for k in units:
            idx = (k*c % N)*N + k*d % N
            assert add[idx] < 0
            add[idx] = i
    # Inclusion-exclusion using the given prime divisors.
    s = N
    for p in ([2, 7, 89] if N == 1246 else [2, 3, 227]):
        s = s//p * (p+1)
    assert rows == s and any(vals) and (len(units)*rows == N*N-add.count(-1))

    def pos(c, d):
        k = add[(c % N)*N + d % N]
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
            c, d = d, c + q*d
            out.append(pos(d, c))
        return out

    # Project to the cyclotomic cosets using the integral table scale.
    for m in (5, 25):
        data = {a: sum(vals[k] for k in symbol(a, m)) for a in range(m) if gcd(a, m) == 1}
        n = m // 5
        row = [sum(data[pow(2, i+n*j, m)] for j in range(4)) for i in range(n)]
        co = [sum(row[k]*comb(k, j) for k in range(n)) % 5 for j in range(n)]
        print("table", N, "m", m, "symbols by increasing unit residue", *data.values())
        print("coset sums", row, "T coefficients mod 5", co)
        if m == 5:
            assert row == [0]
        else:
            assert data[1] % 5
            assert co == ([0, 0, 1, 3, 2] if N == 1246 else [0, 0, 3, 2, 3])

    mod = 1009
    assert all(mod % q for q in range(2, 32))
    piv = {}
    total = 0

    def eqn(row):
        nonlocal total
        total += 1
        assert sum(vals[k]*v for k, v in row.items()) == 0, (total, row)
        if len(piv) == rows - 1:
            return
        r = {k: v % mod for k, v in row.items() if v % mod}
        while r:
            key = max(r)
            c = r.pop(key)
            if key not in piv:
                inv = pow(c, -1, mod)
                piv[key] = [(k, v*inv % mod) for k, v in r.items()]
                return
            for k, v in piv[key]:
                z = (r.get(k, 0) - c*v) % mod
                if z:
                    r[k] = z
                else:
                    r.pop(k, None)

    print('level', N, 'variables', rows)
    for i, (c, d) in enumerate(pairs):
        plus = Counter([i])
        plus[pos(-c, d)] -= 1
        eqn(plus)
        eqn(Counter([i, pos(d, c)]))
        eqn(Counter([i, pos(d, -c-d), pos(-c-d, c)]))
    print('after symmetry and Manin relations', rows - len(piv))
    for ell in [2, 3, 5, 7, 11, 13, 17, 19, 23]:
        if N % ell == 0:
            continue
        ap = trace(MODELS[N], ell)
        for i, (c0, d0) in enumerate(pairs):
            a, b, c, d = lift(c0, d0, N)
            z = Counter({i: -ap})
            z.update(symbol(ell*a, c))
            z.subtract(symbol(ell*b, d))
            for r in range(ell):
                z.update(symbol(a+r*c, ell*c))
                z.subtract(symbol(b+r*d, ell*d))
            eqn(z)
        print('T', ell, 'a', ap, 'remaining', rows - len(piv), 'rows checked', total)
        if len(piv) == rows-1:
            break
    assert len(piv) == rows-1
    print('rank modulo 1009', len(piv), 'coordinates of origin', vals[pos(1, 0)], '/', scale)


if __name__ == "__main__":
    for N in MODELS:
        check(N)
