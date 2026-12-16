"""Dyadic enclosures for the shifted Chebyshev factors. No floating point."""

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, factorial, prod

if not __debug__:
    raise RuntimeError("Enable assertions")

UNIT = 1 << 256


def floor_at(x):
    return int(x.numerator * UNIT // x.denominator)


def bounds(left, right):
    assert left <= right
    return (floor_at(left), -floor_at(-right))


def cheb(k, interval):
    a, b = interval
    last, now = (UNIT, UNIT), (a, b)
    for _ in range(1, k):
        u, v = now
        ops = (2 * a * u, 2 * a * v, 2 * b * u, 2 * b * v)
        new = (min(ops) // UNIT - last[1], -((-max(ops)) // UNIT) - last[0])
        last, now = now, new
    return now


def sign(k, x):
    # Evaluate denominator-cleared Chebyshev recurrence at a rational.
    a, b = x.numerator, x.denominator
    old, now = 1, a
    for _ in range(1, k):
        old, now = now, 2 * a * now - b * b * old
    assert now != 0
    return 1 if now > 0 else -1


@lru_cache(maxsize=None)
def largest(k):
    # cos(pi/k) <= 1-2/k^2 < cos(pi/(2k)).
    a, b = 1 - F(2, k * k), F(1)
    assert sign(k, a) < 0 and sign(k, b) > 0
    for _ in range(200):
        c = (a + b) / 2
        if sign(k, c) > 0:
            b = c
        else:
            a = c
    return a, b


def main():
    choices = factors = grid = roots = above = integer = 0
    for h in (40, 61, 96, 127, 160):
        fixed = h // 2 - 1
        for degree in (fixed, fixed + 1):
            assert 2 * degree <= h
            for z in range(1, fixed + 1):
                assert prod(i - z for i in range(1, degree + 1)) == 0
            for X in (0, 1, 5, 10**9):
                assert (
                    prod(i + (fixed + 2) * X for i in range(1, degree + 1))
                    <= factorial(degree) * (7 + 16 * X) ** degree
                )
            integer += 1
        for r in range(1, h // 20 + 1):
            choices += 1
            A = F(h * h, 144 * r)
            assert A >= 2 * r
            degree = 0
            for i in range(1, r + 1):
                factors += 1
                k = isqrt(int(4 * A / i))
                if k * k * i < 4 * A:
                    k += 1
                degree += k
                low, high = largest(k)

                def factor(w):
                    F0 = (A - w) / (A - i)
                    p, q = (1 + low) * F0 - 1, (1 + high) * F0 - 1
                    return cheb(k, bounds(min(p, q), max(p, q)))

                normal = factor(0)
                assert normal[0] > 8 * UNIT
                for z in range(1, int(A) + 1):
                    a, b = factor(z)
                    assert a <= b
                    grid += 1
                    if z == i:
                        roots += 1
                        assert a <= 0 <= b and b - a < UNIT >> 80
                    if z >= r:
                        assert 8 * max(-a, b) < normal[0]
                for z in (A + F(1, 1000), A + 1, 2 * A):
                    a, b = factor(z)
                    assert a > 0 if k % 2 == 0 else b < 0
                    above += 1
            for parity in (0, 1):
                j = degree + ((parity - degree) % 2)
                assert j % 2 == parity and 2 * j <= h
    print(
        "shifted choices",
        choices,
        "factors",
        factors,
        "grid",
        grid,
        "root enclosures",
        roots,
        "exterior signs",
        above,
        "integer degrees",
        integer,
    )


if __name__ == "__main__":
    main()
