"""Arithmetic of the trial unit lattice. All coefficient and matrix operations are exact."""

import json
from pathlib import Path
from math import isqrt
from flint import fmpz_poly as Poly, fmpz_mat

if not __debug__:
    raise RuntimeError("Enable assertions")


def polynomial(rec):
    p = rec["p"]
    f = Poly(rec["f"])
    X = Poly([0, 1])
    phi = Poly([int(i % p == 0) for i in range(1 + (p - 1) * p)])
    assert f.degree() == p and f[p] == 1 and f[p - 1] == 0 and int(f[0]) % 2
    theta = sum(X ** pow(i, p, p * p) for i in range(1, p))
    z = Poly([1])
    for i in range(p - 1, -1, -1):
        z = (z * theta + f[i]) % phi
    assert not z and pow(2, p - 1, p * p) != 1
    assert pow(3, p - 1, p * p) == 1 if p == 11 else pow(3, p - 1, p * p) != 1
    G = Poly([-18, 4, -4, 1])
    a = 3 - X**2
    assert not ((a**3 - a**2 - 149 * a + 753) % G)
    assert abs(int(G.resultant(G.derivative()))) == 908 * 9
    return f


def mul_beta(a):
    t = len(a) // 3
    d = a[2 * t :]
    return (
        [18 * x for x in d]
        + [x - 4 * y for x, y in zip(a[:t], d)]
        + [x + 4 * y for x, y in zip(a[t:], d)]
    )


def mul_theta(a, f):
    m = len(a) // 3
    return [
        ((a[m * j + i - 1] if i else 0) - f[i] * a[m * j + m - 1])
        for j in range(3)
        for i in range(m)
    ]


def normcheck(w, f):
    d, *a = w
    assert d > 0 and d % 2 == 1 and len(a) == 3 * len(f) - 3
    m = []
    for j in range(3):
        v = a
        for _ in range(len(f) - 1):
            m.append(v)
            v = mul_theta(v, f)
        a = mul_beta(a)
    F = fmpz_mat(m).charpoly()
    n = len(m)
    assert F.degree() == n and F[n] == 1
    assert all(int(F[i]) % d ** (n - i) == 0 for i in range(n))
    return (-1) ** n * int(F[0]) // d**n


def eliminate(piv, z):
    while z:
        j = z.bit_length() - 1
        if j not in piv:
            piv[j] = z
            return
        z ^= piv[j]


def residual(rec):
    p = rec["p"]
    f = Poly(rec["f"])
    a = rec["units"]
    piv = {}
    news = []
    for q in range(5, 40000, 2):
        if q in (p, 227) or any(q % i == 0 for i in range(3, isqrt(q) + 1, 2)):
            continue
        if pow(q, p - 1, p * p) != 1 or any(w[0] % q == 0 for w in a):
            continue
        X = [x for x in range(q) if int(f(x)) % q == 0]
        if len(X) != p:
            continue
        for x in X:
            for z in range(q):
                if (z * (z - 2) ** 2 - 18) % q:
                    continue
                V = [pow(x, i, q) * pow(z, j, q) % q for j in range(3) for i in range(p)]
                y = [-1] + [
                    sum(k * b for k, b in zip(w[1:], V)) * pow(w[0], -1, q) % q for w in a
                ]
                assert all(y)
                row = sum((pow(v, (q - 1) // 2, q) == q - 1) << i for i, v in enumerate(y))
                old = len(piv)
                eliminate(piv, row)
                if old != len(piv) and q not in news:
                    news.append(q)
                if len(piv) == 2 * p:
                    return len(piv), news
    raise ArithmeticError(len(piv))


def check(rec):
    p = rec["p"]
    polynomial(rec)
    assert len(rec["units"]) == 2 * p - 1
    assert all(abs(normcheck(v, rec["f"])) == 1 for v in rec["units"])
    print("p", p, "units and sign", 2 * p, "full residue rank and primes", *residual(rec))


if __name__ == "__main__":
    for w in json.loads(Path(__file__).with_name("Candidates.json").read_text()):
        check(w)
