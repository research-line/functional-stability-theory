"""An analytic index certificate in the compositum of a cubic and a real cyclic field."""

from pathlib import Path
from math import prod
import json
from flint import ctx, arb as R, acb as C, arb_mat, fmpz_poly

if not __debug__:
    raise RuntimeError("Enable assertions")


def btrace(q):
    # Trace on the standard S3 representation. Use the depressed cubic x^3 - 4x - 12.
    if q == 2:
        return 0
    if q == 227:
        return 1
    if pow(-227, (q - 1) // 2, q) == q - 1:
        return 0

    def mul(a, b):
        x, y, z = a
        u, v, w = b
        cross_term = y * w + z * v
        h = z * w
        return (
            (x * u + 12 * cross_term) % q,
            (x * v + y * u + 4 * cross_term + 12 * h) % q,
            (x * w + z * u + y * v + 4 * h) % q,
        )

    j = q
    t = (1, 0, 0)
    x = w = (0, 1, 0)
    while j:
        if j % 2:
            t = mul(t, w)
        j //= 2
        w = mul(w, w)
    return 2 if t == x else -1


def coeffs(m):
    div = list(range(m + 1))
    v = [0, 1] + [None] * (m - 1)
    for n in range(2, m + 1):
        q = div[n]
        if q == n:
            v[n] = btrace(q)
            for k in range(n * n, m + 1, n):
                div[k] = n
        else:
            t = n // q
            eps = 0 if q in (2, 227) else (1 if v[q] else -1)
            v[n] = v[q] * v[t] - (eps * v[t // q] if t % q == 0 else 0)
    return v


def char_index(p, n):
    if p == 1:
        return 0
    return ((1 - pow(n, p - 1, p * p)) // p) % p


def artin(p, tail):
    pi = R.pi()
    A = R(908).sqrt() * p**2 / (2 * pi)
    m = 5 * p**2 * tail
    assert A < 5 * p**2
    v = coeffs(m)
    z = (-1 / A).exp()
    F = [R(0)] * p
    G = [R(0)] * p
    H = [R(0)] * p
    for n in range(1, m + 1):
        if not v[n] or (p != 1 and n % p == 0):
            continue
        j = char_index(p, n)
        t = R(n) / A
        y = v[n] * (-t).exp()
        F[j] += y
        G[j] += y / n
        H[j] += v[n] * t.expint(1) / A
    small = z ** (m + 1) / (1 - z)
    big = small * (m + 1 + z / (1 - z))

    def ball(x, e):
        return x + C(R(0, e), R(0, e))

    def phase(j):
        return C(R(2 * j) / p).exp_pi_i()

    def val(j):
        a = [phase((j * k) % p) for k in range(p)]
        theta = ball(sum(x * t for x, t in zip(a, F)), big)
        assert abs(theta) > 0
        sign = theta / theta.conjugate()
        head = ball(sum(x * t for x, t in zip(a, G)), small)
        dual = ball(sum(x.conjugate() * t for x, t in zip(a, H)), small)
        return head + sign * dual

    if p == 1:
        L = val(0)
        assert L.imag.contains(0) and L.real > 0
        return L.real
    return prod(abs(val(j)) ** 2 for j in range(1, (p + 1) // 2))


def abelian(p):
    # Product of the nontrivial Dirichlet values.
    m = p * p
    b = [R(0)] * p
    for i in range(1, m):
        if i % p:
            b[char_index(p, i)] += (2 * (R(i) / m).sin_pi()).log()
    return prod(
        abs(sum(C(R(2 * i * j) / p).exp_pi_i() * t for i, t in enumerate(b))) ** 2 / m
        for j in range(1, (p + 1) // 2)
    )


def regulator(rec):
    p = rec["p"]
    r = 2 * p - 1
    G = fmpz_poly([-18, 4, -4, 1])
    B = [x for x, m in G.complex_roots() if x.imag.is_zero() or x.imag > 0]
    assert len(B) == 2
    roots = [x.real for x, m in fmpz_poly(rec["f"]).complex_roots() if x.imag.is_zero()]
    assert len(roots) == p

    def column(w, z):
        calc = [w**j * z**i for j in range(3) for i in range(p)]
        row = []
        for d, *a in rec["units"]:
            assert len(a) == 3 * p
            x = sum(k * t for k, t in zip(a, calc)) / d
            assert abs(x) > 0
            row.append(abs(x).log() * (1 if w.imag.is_zero() else 2))
        return row

    vals = [column(w, z) for w in B for z in roots]
    assert all(sum(x).contains(0) for x in zip(*vals))
    det = abs(arb_mat(vals[:-1]).det())
    assert len(vals) == r + 1 and det > 0
    return det


def certify(record):
    p = record["p"]
    r = 2 * p - 1
    ctx.prec = {5: 352, 7: 496, 11: 896}[p]
    tail = {5: 140, 7: 202, 11: 365}[p]
    d = (908**p) * p ** (6 * (p - 1))
    b = ctx.prec
    ctx.prec = 2 * b + 256
    R0 = regulator(record)
    ctx.prec = b
    H = (
        2
        * R(d).sqrt()
        * artin(1, tail)
        * abelian(p)
        * artin(p, tail)
        / (2**p * (2 * R.pi()) ** p)
    )
    error = abs(R0 - H) * (16 * r) ** r
    print(p, "unit regulator", R0.str(26), "analytic hR", H.str(26))
    print("scaled error", error.str(8), "quotient", (H / R0).str(20))
    assert error < 1


if __name__ == "__main__":
    for rec in json.loads(Path(__file__).with_name("Candidates.json").read_text()):
        certify(rec)
