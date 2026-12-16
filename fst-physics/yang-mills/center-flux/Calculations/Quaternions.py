"""Independent exact Wilson plaquette check using unit quaternions.
No curvature matrix is used to form the Wilson action. The scalar and
adjoint branches are compared as formal power series through order two.
"""

import itertools as it
import random
from fractions import Fraction as F

one = (F(1), F(0), F(0), F(0))
zero = (F(0),) * 4


def sumq(*args):
    return tuple(map(sum, zip(*args)))


def scale(c, v):
    return tuple(c * x for x in v)


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def norm(p):
    return sum(x * x for x in p)


def prod(p, q):
    return [sumq(*(mul(p[k], q[j - k]) for k in range(j + 1))) for j in range(3)]


def inv(p):
    return [conj(q) for q in p]


def ad(g, v):
    return mul(mul(g, v), conj(g))


def test(shape, g, seed):
    assert norm(g) == 1
    d = len(shape)

    def step(v, i):
        if i and v[i] == shape[i] - 1:
            return None
        return v[:i] + ((v[i] + 1) % shape[i],) + v[i + 1 :]

    rng = random.Random(seed)
    links = {}
    points = list(it.product(*map(range, shape)))
    for v in points:
        for i in range(d):
            if step(v, i) is None:
                continue
            tree = (i == 0 and v[0] < shape[0] - 1) or (
                i > 0 and v[0] == 0 and not any(v[i + 1 :])
            )
            anchor = i == 0 and v[0] == shape[0] - 1 and not any(v[1:])
            a = (
                zero
                if tree or anchor
                else (F(0),) + tuple(F(rng.randint(-3, 3)) for _ in range(3))
            )
            f = g if i == 0 and v[0] == shape[0] - 1 else one
            U = [f, mul(a, f), scale(-norm(a) / 2, f)]
            assert prod(U, inv(U)) == [one, zero, zero]
            links[v, i] = (U, f, a)
    m = 0
    for v in points:
        for i, j in it.combinations(range(d), 2):
            u, w = step(v, i), step(v, j)
            if u is None or w is None:
                continue
            first, second, third, last = [links[e] for e in ((v, i), (u, j), (w, i), (v, j))]
            P = prod(prod(first[0], second[0]), prod(inv(third[0]), inv(last[0])))
            DA = sumq(
                first[2],
                ad(first[1], second[2]),
                scale(-1, ad(last[1], third[2])),
                scale(-1, last[2]),
            )
            assert P[0] == one and P[1] == DA and DA[0] == 0
            assert -P[2][0] == norm(DA) / 2
            m += 1
    return m


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for shape in [(4, 2, 2), (5, 2, 3, 2), (4, 3, 2, 3)]:
        n = 0
        for g in [
            one,
            scale(-1, one),
            scale(F(1, 2), (1, 1, -1, 1)),
            scale(F(1, 5), (3, 0, 4, 0)),
        ]:
            for seed in [54, 89]:
                n += test(shape, g, seed)
        print(shape, "exact oriented face checks", n)
