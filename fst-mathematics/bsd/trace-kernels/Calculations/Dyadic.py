"""Descent images using residue fields and a filtered square-class calculation mod 4."""

from pathlib import Path
import json
from flint import nmod_poly as Poly

if not __debug__:
    raise RuntimeError("Enable assertions")


def setup(rec):
    p = rec["p"]
    one = Poly([1], 4)
    t = Poly([0, 1], 4)
    f = Poly(rec["f"], 4)

    def power(x, n):
        z = one
        while n:
            if n % 2:
                z = z * x % f
            n //= 2
            x = x * x % f
        return z

    def inverse(x):
        y = power(x, 2 * (2**p - 1) - 1)
        assert x * y % f == one
        return y

    def ev(coef, x):
        z = Poly([], 4)
        for a in reversed(coef):
            z = (z * x + int(a)) % f
        return z

    def parity(x):
        return sum((int(x[j]) % 2) << j for j in range(p))

    def half(x):
        assert not parity(x)
        return Poly([int(x[j]) // 2 for j in range(p)], 4)

    u = t * t % f
    frob = (u - ev(f.coeffs(), u) * inverse(ev(f.derivative().coeffs(), u))) % f
    assert ev(rec["f"], frob) == 0
    assert not parity(frob - u)

    def normal(a, b, c):
        d = inverse(a)
        return (b * d % f, c * d % f)

    def mul(g, h):
        x, y = g
        z, w = h
        return normal(
            (one + 2 * (x * w + y * z)) % f, (x + z + 2 * y * w) % f, (y + w + x * z) % f
        )

    def conjugate(g):
        return tuple(ev(h.coeffs(), frob) for h in g)

    def grade(g):
        x, y = g
        k = parity(x)
        if k:
            return k << p
        b = power(y, 2 ** (p - 1))
        c = half(y - b * b % f)
        return parity(half(x) + b + (c * c % f))

    def element(w):
        d, *a = w
        assert d % 2 == 1
        return normal(*(Poly(a[i : i + p], 4) for i in range(0, 3 * p, p)))

    def point(j):
        a = power(t, j)
        y = power(a, 3)
        x = (one + a * a) % f
        z = (((x - 1) * x - 149) * x + 753 - y * y) % f
        assert not parity(z)
        v = inverse((3 * x * x - 2 * x - 149) % f)
        x = (x - z * v) % f
        assert (((x - 1) * x - 149) * x + 753 - y * y) % f == 0
        return normal(x - 3, 0 * one, one)

    return mul, conjugate, grade, element, point


def test(rec):
    p = rec["p"]
    mul, aut, bits, read, point = setup(rec)
    piv = {}

    def add(u, v=0):
        while True:
            key = (v << (2 * p)) + bits(u)
            if not key:
                return
            j = key.bit_length() - 1
            if j not in piv:
                piv[j] = u, v
                return
            x, y = piv[j]
            u = mul(u, x)
            v ^= y
            assert ((v << (2 * p)) + bits(u)).bit_length() <= j

    for j in range(p):
        add(point(j))
    assert len(piv) == p
    print("local", p, len(piv))
    if p == 11:
        from Ternary import tables

        v, mask, signs, left = tables(rec)
    else:
        mask = [0] * len(rec["units"])
    for w, h in zip(rec["units"], mask):
        u = read(w)
        add(mul(u, aut(u)), h)
    print("with relative units", p, len(piv), sorted(piv))
    assert len(piv) == 2 * p - 1
    if p == 11:
        u = read(v)
        for j in range(p - 1):
            add(mul(u, aut(u)), signs ^ left(signs))
            u = aut(u)
            signs = left(signs)
        print("with relative pairs", p, len(piv), sorted(piv))
        assert len(piv) == 3 * p - 2


if __name__ == "__main__":
    for w in json.loads(Path(__file__).with_name("Candidates.json").read_text()):
        test(w)
