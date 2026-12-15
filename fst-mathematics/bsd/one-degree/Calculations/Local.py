"""Independent finite-field witnesses for the two curves. Python 3, no packages."""
from math import isqrt, gcd
from LineCheck import MODELS, trace
from itertools import combinations

PRIMES = {
    1246: [2251, 2851, 3851, 4651, 9851, 18451],
    2724: [251, 601, 751, 1801, 2851, 4051, 17401],
}


def local(N, q):
    assert q % 25 == 1 and gcd(q, N) == 1
    assert all(q % k for k in range(2, isqrt(q)+1))
    a1, a2, a3, a4, a6 = MODELS[N]
    a = trace(MODELS[N], q)
    m = q+1-a
    assert m % 25 == 0

    def inside(U):
        if U is None:
            return True
        x, y = U
        return (y*y+(a1*x+a3)*y-(x**3+a2*x*x+a4*x+a6)) % q == 0

    def add(P, Q):
        if P is None or Q is None:
            return P or Q
        x, y = P
        z, t = Q
        if x == z:
            if (t+y+a1*x+a3) % q == 0:
                return None
            assert y == t
            s = ((3*x*x+2*a2*x+a4-a1*y)*pow(2*y+a1*x+a3, -1, q)) % q
        else:
            s = ((t-y)*pow(z-x, -1, q)) % q
        u = (s*s+a1*s-a2-x-z) % q
        v = (s*(x-u)-y-a1*u-a3) % q
        R = (u, v)
        assert inside(R)
        return R

    def mul(k, P):
        assert inside(P) and k >= 0
        T = None
        while k:
            if k % 2:
                T = add(T, P)
            k //= 2
            P = add(P, P)
        return T

    def point():
        for x in range(q):
            for y in range(q):
                P = x, y
                if inside(P) and mul(m//5, P) is not None:
                    return P

    G = point()
    assert G is not None and mul(m, G) is None
    T = mul(m//5, G)
    assert T is not None and mul(5, T) is None
    if N == 2724:
        cols = [mul(m//5, (x % q, y % q)) for x, y in [(-13, 18), (7, -2)]]
        row = tuple(next(z for z in range(5) if mul(z, T) == U) for U in cols)
    else:
        row = None
    print(q, a, m, G, T, row)
    return row


if __name__ == "__main__":
    for N in MODELS:
        w = 3 if N == 1246 else 7
        a = trace(MODELS[N], w)
        d = (a*a-4*w) % 5
        assert d in (2, 3) and trace(MODELS[N], 5) % 5 not in (0, 1)
        print(N, 'Frobenius at', w, 'trace', a, 'discriminant mod 5', d)
        rows = [local(N, q) for q in PRIMES[N]]
        if N == 2724:
            for x, y in [(-13, 18), (7, -2)]:
                assert y*y == x**3-x*x-149*x+753
            (a, b), (c, d) = rows[:2]
            assert (a*d-b*c) % 5
            print('nonzero minors', sum((a*d-b*c) % 5 != 0
                  for (a, b), (c, d) in combinations(rows, 2)))
