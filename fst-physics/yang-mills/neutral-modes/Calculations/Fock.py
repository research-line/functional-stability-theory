"""Fock product identity, independent symbolic expansions and a rational bound."""

from fractions import Fraction as Q
from itertools import product
from math import comb
from math import factorial as fac


def accumulate(u, i, j, v):
    u[i, j] = u.get((i, j), 0) + v


def derive(poly, axis, beta):
    # Differentiate exp(beta*x*y) times poly, with exponential factored out.
    u = {}
    for (i, j), c in poly.items():
        if axis == 0:
            if i:
                accumulate(u, i - 1, j, c * i)
            accumulate(u, i, j + 1, c * beta)
        else:
            if j:
                accumulate(u, i, j - 1, c * j)
            accumulate(u, i + 1, j, c * beta)
    return u


count = 0
for beta in (Q(1, 2), Q(1), Q(7, 3), Q(67)):
    for i, j in product(range(14), repeat=2):
        u = {(0, 0): Q(1)}
        for a in range(i):
            u = derive(u, 0, beta)
        for a in range(j):
            u = derive(u, 1, beta)
        u = {z: c / beta ** (i + j) for z, c in u.items()}
        v = {
            (j - order, i - order): comb(i, order) * comb(j, order) * fac(order) / beta**order
            for order in range(1 + min(i, j))
        }
        assert u == v
        count += 1
print("factored product identities", count)


# One-dimensional tests: sum_b K(x,y)(D_bF(x))^2/(b! beta^b) against squared changes.
def d(f, x, k):
    return sum(Q(c * comb(i, k)) * x ** (i - k) for i, c in enumerate(f) if i >= k)


def interval(x):
    # Taylor remainder: |x| <= 2 and exp(2)<9 by the positive series.
    assert abs(x) <= 2
    p = sum(x**k / fac(k) for k in range(54))
    err = 9 * abs(x) ** 54 / fac(54)
    return p - err, p + err


runs = 0
for beta in (Q(1, 2), Q(1), Q(2)):
    xs = [Q(i, 3) for i in range(-3, 4)]
    bounds = {(x, y): interval(beta * x * y) for x in xs for y in xs}
    for size in (1, 2, 3, 6, 9, 12):
        f = [(-1) ** (i // 2) * (i + 1) for i in range(size + 1)]
        for t in (0, 1, 2, 3):
            mass = {x: 1 + ((x.numerator + 7) ** (2 + t)) % 23 for x in xs}
            rhs = lhs = 0
            for x in xs:
                v = sum(fac(k) * d(f, x, k) ** 2 / beta**k for k in range(1, size + 1))
                for y in xs:
                    lower, h = bounds[x, y]
                    assert lower > 0
                    rhs += mass[x] * mass[y] * lower * v
                    lhs += mass[x] * mass[y] * h * (d(f, x, 0) - d(f, y, 0)) ** 2
            assert rhs > lhs
            runs += 1
print("rational enclosures", runs)
