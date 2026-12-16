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


logs = {pow(2, j, 125): j % 25 for j in range(100)}


def char_index(p, n):
    if p == 1:
        return 0
    return logs[n % 125] % p


def conductor(p):
    return {1: 1, 5: 25, 25: 125}[p]


def artin(p, tail):
    pi = R.pi()
    A = R(908).sqrt() * conductor(p) / (2 * pi)
    m = 5 * conductor(p) * tail
    assert A < 5 * conductor(p)
    v = coeffs(m)
    z = (-1 / A).exp()
    F = [R(0)] * p
    G = [R(0)] * p
    H = [R(0)] * p
    for n in range(1, m + 1):
        if not v[n] or (p != 1 and n % 5 == 0):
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
    return prod(abs(val(j)) ** 2 for j in range(1, (p + 1) // 2) if j % 5)


def abelian(p):
    # Product of the nontrivial Dirichlet values.
    m = conductor(p)
    b = [R(0)] * p
    for i in range(1, m):
        if i % 5:
            b[char_index(p, i)] += (2 * (R(i) / m).sin_pi()).log()
    return prod(
        abs(sum(C(R(2 * i * j) / p).exp_pi_i() * t for i, t in enumerate(b))) ** 2 / m
        for j in range(1, (p + 1) // 2)
        if j % 5
    )


def reg():
    old = json.loads(Path("First.json").read_text())
    w = json.loads(Path("Vector.json").read_text())
    bvals = [
        b for b, n in fmpz_poly([-18, 4, -4, 1]).complex_roots() if b.imag.is_zero() or b.imag > 0
    ]
    assert len(bvals) == 2

    def phase(j, m):
        return sum((2 * R(pow(2, j + k * (m // 5), m)) / m).cos_pi() for k in range(4))

    eta = [phase(j, 25) for j in range(5)]
    th = [phase(j, 125) for j in range(25)]

    def plus(j):
        return 2 * (2 * R(pow(2, j, 125)) / 125).cos_pi()

    units = [plus(j) * plus(j + 25) for j in range(25)]
    vals = []
    for b in bvals:
        wt = 1 if b.imag.is_zero() else 2
        q = []
        for j in range(25):
            vec = (
                [R(1)]
                + [eta[(j + i) % 5] for i in range(4)]
                + [th[(j + i) % 25] for i in range(20)]
            )
            a, c, t = (sum(z * v for z, v in zip(row, vec)) for row in w)
            q.append(a + b * c + b * (b - 2) * t / 3)
        for j in range(25):
            v = [b**h * eta[j % 5] ** i for h in range(3) for i in range(5)]
            row = [sum(k * f for k, f in zip(a, v)) / d for d, *a in old["units"]]
            row += [units[(j + i) % 25] for i in range(20)]
            row += [q[(j + i) % 25] for i in range(20)]
            assert len(row) == 49 and all(abs(x) > 0 for x in row)
            vals.append([wt * abs(x).log() for x in row])
    assert len(vals) == 50 and all(sum(x).contains(0) for x in zip(*vals))
    det = abs(arb_mat(vals[:-1]).det())
    assert det > 0
    return det


def analytic(tail):
    d = 908**25 * 5**204
    v = 2 * R(d).sqrt() / (2**25 * (2 * R.pi()) ** 25)
    for p in (1, 5, 25):
        if p != 1:
            v *= abelian(p)
        v *= artin(p, tail)
    return v


def run(b=1248, t=820):
    ctx.prec = b + 725
    V = reg()
    print("regulator", V.str(28))
    ctx.prec = b
    H = analytic(t)
    print("analytic hR", H.str(28))
    print("H/V", (H / V).str(28))
    print("V/H", (V / H).str(28))
    error = abs(H - V) * (16 * 49) ** 49
    print("scaled error", error.str(8))
    assert error < 1
    print("Integer test passed")


if __name__ == "__main__":
    run()
