"""Descent images using residue fields and a filtered square-class calculation mod 4."""

from flint import nmod_poly as Poly

if not __debug__:
    raise RuntimeError("Enable assertions")


from Exact import period, cm


def setup():
    p = 100
    one = Poly([1], 4)
    t = Poly([int(x) % 4 for x in period(0)], 4)
    f = Poly([int(i % 25 == 0) for i in range(101)], 4)
    z = Poly([0, 1], 4)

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

    frob = z * z
    assert power(t, 2**25) == t or not parity(power(t, 2**25) - t)
    assert parity(power(t, 32) - t)
    assert power(z, 125) == one and power(z, 25) != one
    assert pow(2, 20, 125) != 1 and pow(2, 50, 125) != 1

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

    def element(j):
        a, b, c = (Poly([int(h) % 4 for h in y], 4) for y in cm(j))
        return normal(a, (b - 6 * c) % f, (3 * c) % f)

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


def run():
    mul, aut, bits, read, point = setup()
    piv = {}

    def add(u):
        while True:
            key = bits(u)
            if not key:
                return
            j = key.bit_length() - 1
            if j not in piv:
                piv[j] = u
                return
            u = mul(u, piv[j])
            assert bits(u).bit_length() <= j

    for i in range(25):
        add(point(i))
    assert len(piv) == 25
    print("local dyadic point classes", len(piv))
    for j in range(20):
        u = read(j)
        v = u
        for i in range(5):
            v = aut(v)
        assert v == read(j + 5)
        add(mul(u, v))
    print("after new", len(piv), sorted(piv))
    assert len(piv) == 45
    for j in range(20, 25):
        add(mul(read(j), read((j + 5) % 25)))
    assert len(piv) == 45
    print("conjugate closure verified")


if __name__ == "__main__":
    run()
