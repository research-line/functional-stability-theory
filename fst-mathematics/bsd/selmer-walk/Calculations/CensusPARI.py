"""Independent prime-by-prime enumeration with Sage and PARI.
Run with sage -python -B CensusPARI.py > pari.tsv, then compare with
the output of Census.cpp. Files include all good q = 1 mod 5.
"""
from sage.all import pari, prime_range
import sys

BOUND = 25_000_000
MODEL = [0, -1, 0, -149, 753]
POINTS = [[-13, 18], [7, -2]]
CURVE = pari.ellinit(MODEL)


def v5(x):
    assert x > 0
    a = 0
    while x % 5 == 0:
        a += 1
        x //= 5
    return a


def prime(q):
    m = q + 1 - int(CURVE.ellap(q))
    k = min(4, v5(q-1), v5(m))
    if k == 0:
        return m, 0, 0, 0
    eq = pari.ellinit(MODEL, q)
    orders = list(map(int, eq.ellgroup()))
    assert len(orders) in (1, 2)
    assert m == (orders[0] if len(orders) == 1 else orders[0]*orders[1])
    if sum(u % 5 == 0 for u in orders) == 2:
        return m, -1, 0, 0
    Q = 5**k
    x, y = [eq.ellmul(P, m // Q) for P in POINTS]
    a, b = [int(eq.ellorder(P)) for P in (x, y)]
    assert Q % a == Q % b == 0
    h = max(a, b)
    if h == 1:
        return m, k, 0, 0
    g, v = (x, y) if a >= b else (y, x)
    log = next(t for t in range(h) if eq.ellmul(g, t) == v)
    u = Q // h
    return (m, k, u, u*log) if a >= b else (m, k, u*log, u)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions")
    for value in prime_range(11, BOUND + 1):
        q = int(value)
        if q % 5 == 1 and 2724 % q:
            print(q, *prime(q), sep="\t")
