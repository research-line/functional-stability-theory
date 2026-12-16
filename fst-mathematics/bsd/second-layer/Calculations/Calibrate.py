"""Calibrate E=2724a1 and certify a nonzero second complex derivative."""

from flint import arb as R, ctx
from math import factorial
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")

ctx.prec = 220
N = 2724
pi = R.pi()
c = 2 * pi / R(N).sqrt()


def f(x):
    return ((x - 1) * x - 149) * x + 753


def omega():
    lo, hi = F(-15), F(-13)
    for _ in range(220):
        z = (lo + hi) / 2
        if f(z) > 0:
            hi = z
        else:
            lo = z
    assert f(lo) < 0 < f(hi)
    r = R(lo.numerator) / lo.denominator + R(0, R((hi - lo).numerator) / (hi - lo).denominator)
    a = 3 * r - 1
    b = (3 * r * r - 2 * r - 149).sqrt()
    u, v = R(1), ((2 + a / b) / 4).sqrt()
    assert 0 < v < u
    for _ in range(10):
        u, v = (u + v) / 2, (u * v).sqrt()
    assert abs(u - v) < R("1e-56")
    z = pi / (b.sqrt() * (u + R(0, "1e-56")))
    return z


def trace(p):
    if p in (2, 3, 227):
        return {2: 0, 3: -1, 227: -1}[p]
    sq = {x * x % p for x in range(p)}
    return sum(1 if y not in sq else -1 for x in range(p) if (y := f(x) % p))


def coeff(n):
    div = list(range(n + 1))
    v = [0, 1] + [None] * (n - 1)
    for m in range(2, n + 1):
        p = div[m]
        if p == m:
            v[m] = trace(m)
            for k in range(m * m, n + 1, m):
                div[k] = m
        else:
            t = m // p
            v[m] = v[p] * v[t] - (p * v[t // p] if N % p and t % p == 0 else 0)
        assert abs(v[m]) <= 2 * m
    return v


def symbol(v, a, q, eps):
    h = -pow(a * N, -1, q) % q
    w = [(R(2 * k) / q).cos_pi() for k in range(q)]
    z = (-c / q).exp()
    b = R(0)
    for m in range(len(v) - 1, 0, -1):
        b = (b + (w[m * a % q] + eps * w[m * h % q]) * v[m] / m) * z
    r = 4 * z ** len(v) / (1 - z)
    assert r < R("1e-7")
    return h, b + R(0, r)


def derivative(v, M=200, K=170):
    d = R(0)
    for m in range(1, M + 1):
        t = c * m
        assert t < 25
        if not v[m]:
            continue
        b = R(0)
        for k in range(K, 0, -1):
            b = (b + R(1) / (k * k)) * (-t) / k
        J = (t.log() + R.const_euler()) ** 2 / 2 + pi**2 / 12 + b
        d += 4 * v[m] * J / m
    u = c * (M + 1)
    err1 = R(8 * M) * 25 ** (K + 1) / (factorial(K + 1) * (K + 1) ** 2)
    err2 = 8 * (-u).exp() / (u * u * (1 - (-c).exp()))
    assert err1 + err2 < R("1e-10")
    return d + R(0, err1 + err2)


if __name__ == "__main__":
    period = omega()
    v = coeff(10000)
    print("Omega", period)
    for sgn in (1, -1):
        h, x = symbol(v, 1, 49, sgn)
        print("sign", sgn, "second cusp", h, "quotient", x / period)
        if sgn == -1:
            assert x / period > R("0.59")
    z = derivative(v)
    print("L''(1), for positive sign", z)
    assert R("5.89288553") < z < R("5.89288554")
    h, x = symbol(v, 1, 49, 1)
    assert R("-0.51") < x / period < R("-0.49")
