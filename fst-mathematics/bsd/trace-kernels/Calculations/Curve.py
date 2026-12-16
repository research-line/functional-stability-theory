"""Short finite-field and integral checks for the curve."""

if not __debug__:
    raise RuntimeError("Enable assertions")


def f(x):
    return x**3 - x * x - 149 * x + 753


def derivative(x):
    return 3 * x * x - 2 * x - 149


def points(q):
    return {None} | {(x, y) for x in range(q) for y in range(q) if (f(x) - y * y) % q == 0}


def plus(S, T, q):
    if S is None:
        return T
    if T is None:
        return S
    x, y = S
    u, v = T
    if x == u and (y + v) % q == 0:
        return None
    h = (derivative(x) * pow(2 * y, -1, q) if x == u else (y - v) * pow(x - u, -1, q)) % q
    z = (h * h + 1 - x - u) % q
    return z, (h * (x - z) - y) % q


if __name__ == "__main__":
    b2, b4, b6, b8 = -4, -298, 3012, -4 * 753 - 149**2
    c4 = b2**2 - 24 * b4
    c6 = -(b2**3) + 36 * b2 * b4 - 216 * b6
    D = -b2 * b2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6
    assert (c4, c6, D) == (7168, -607616, -(2**8) * 3**2 * 227)
    assert c4**3 - c6**2 == 1728 * D
    P, Q = (-13, 18), (7, -2)
    assert f(P[0]) == P[1] ** 2 and f(Q[0]) == Q[1] ** 2
    assert (3 * P[0] - 1, derivative(P[0]), 2 * P[1]) == (-40, 384, 36)
    for q in (3, 227):
        (r,) = [j for j in range(q) if f(j) % q == derivative(j) % q == 0]
        assert pow(3 * r - 1, (q - 1) // 2, q) == q - 1
        print("nonsplit node", q, r)
    for q, n in [(5, 8), (7, 13), (11, 15), (47, 48)]:
        group = points(q)
        assert len(group) == n
        halves = {plus(T, T, q) for T in group}
        x, y = [(a % q, b % q) for a, b in (P, Q)]
        assert x in group and y in group and halves <= group
        checks = [int(T in halves) for T in (x, y, plus(x, y, q))]
        print(q, n, checks)
        if q == 47:
            assert checks == [0, 0, 0]
    for ell in (2, 3, 227):
        for p in (5, 7, 11):
            assert (pow(ell, p - 1, p * p) == 1) == ((ell, p) in ((3, 11), (227, 7)))

    # Each row tests R -> [#E(F_l)/p] R mod l, in units of the image of P.
    def multiple(n, point, ell):
        t = None
        for _ in range(n):
            t = plus(t, point, ell)
        return t

    for p, witnesses in (
        (5, [(11, 15, (5, 8), 4), (13, 20, (3, 5), 2)]),
        (7, [(37, 42, (13, 17), 1), (41, 42, (12, 4), 5)]),
        (11, [(17, 22, (1, 14), 9), (79, 88, (63, 72), 3)]),
    ):
        for ell, n, g, j in witnesses:
            assert ell not in (2, 3, p, 227) and all(ell % i for i in range(2, ell))
            group = points(ell)
            assert len(group) == n and n % p == 0 and (n // p) % p
            x, y = [(a % ell, b % ell) for a, b in (P, Q)]
            assert x in group and y in group and g in group and g is not None
            assert multiple(n // p, x, ell) == g and multiple(p, g, ell) is None
            assert multiple(n // p, y, ell) == multiple(j, g, ell)
            print("basis", p, ell, n, g, (1, j))
        assert (witnesses[1][3] - witnesses[0][3]) % p
