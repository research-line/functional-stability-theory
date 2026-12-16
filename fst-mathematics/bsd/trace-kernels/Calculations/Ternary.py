"""A condition over Q_3 at the eleven split places."""

from pathlib import Path
from math import lcm
from fractions import Fraction as F
from flint import fmpz_poly as P
from Units import normcheck
import json


def step():
    t = P([0, 1])
    phi = P([int(i % 11 == 0) for i in range(111)])
    z = sum(t ** pow(j, 11, 121) for j in range(1, 11))
    w = sum(t ** (2 * pow(j, 11, 121) % 121) for j in range(1, 11)) % phi
    basis = [z**j % phi for j in range(11)]
    M = [[F(int(b[i])) for b in basis + [w]] for i in range(110)]
    for j in range(11):
        k = next(i for i in range(j, 110) if M[i][j])
        M[j], M[k] = M[k], M[j]
        M[j] = [x / M[j][j] for x in M[j]]
        for k in range(110):
            if k != j and M[k][j]:
                M[k] = [x - M[k][j] * y for x, y in zip(M[k], M[j])]
    u = [M[j][-1] for j in range(11)]
    d = lcm(*(x.denominator for x in u))
    v = [int(x * d) for x in u]
    assert sum(c * y for c, y in zip(v, basis)) == d * w
    return d, P(v)


def order(t):
    assert t
    j = 0
    while t % 3 == 0:
        t //= 3
        j += 1
    return j


def roots(f, digits):
    # Every congruence representative returned has a Hensel witness.
    x = [0]
    v = 1
    fp = f.derivative()
    for i in range(1, 34):
        x = [r + k * v for r in x for k in range(3) if int(f(r + k * v)) % (3 * v) == 0]
        v *= 3
        if i >= digits:
            m = 3**digits
            y = {
                r % m
                for r in x
                if fp(r) and i > 2 * order(int(fp(r))) and i - order(int(fp(r))) >= digits
            }
            if len(y) == f.degree():
                return sorted(y)
    raise ArithmeticError(len(x))


def tables(rec):
    a = rec["units"]
    w = json.loads(Path(__file__).with_name("Pair.json").read_text())
    assert abs(normcheck(w, rec["f"])) == 9
    d, S = step()
    n = 2 + max(order(element[0]) for element in a + [w])
    h = n + order(d)
    f = P(rec["f"])
    R = roots(f, h)
    B = roots(P([-18, 4, -4, 1]), h)
    assert [z % 3 for z in B].count(0) == 1
    B.sort(key=lambda t: t % 3)
    m = 3**n
    data = {t % m: t for t in R}
    assert len(data) == 11
    r = min(R)
    T = []
    for j in range(11):
        T.append(r)
        b = int(S(r))
        g = 3 ** order(d)
        assert b % g == 0
        r = data[(b // g) * pow(d // g, -1, m) % m]
    assert r == T[0] and len(set(T)) == 11

    def signs(v):
        b, *c = v
        k = 3 ** order(b)
        mask = 0
        growth = []
        for j, t in enumerate(T):
            tmp = [sum(x * t**i for i, x in enumerate(c[e : e + 11])) for e in (0, 11, 22)]

            def at(z):
                u = tmp[0] + z * tmp[1] + z * z * tmp[2]
                assert u % k == 0
                x = (u // k) * pow(b // k, -1, 9) % 9
                assert x
                e = order(x)
                s = x // (3**e) % 3
                return e, int(s == 2)

            v0, v1, v2 = map(at, B)
            assert v0[0] == 0 and v1[0] == v2[0]
            growth.append(v1[0])
            mask |= (v1[1] ^ v2[1] ^ v1[0]) << j
        return mask, sum(growth)

    def left(z):
        return z // 2 + ((z % 2) << 10)

    A = []
    for u in a:
        x, t = signs(u)
        assert t == 0
        A.append(x ^ left(x))
    x, t = signs(w)
    assert t == 1
    return w, A, x, left
