"""Exact axis-exchange test, not a simulation of a connected Lie group.

A 3-dimensional periodic Z/3 gauge model, in the spatial Fourier basis.
Lattice 2 x n x t, with oriented positive edges (parallel edges at size 2).
The plaquette factor (a+b*z+b*conj(z))/(a+2*b) is real and positive.
All traces below omit the common denominator (a+2*b)^(6*n*t).
The pair of integers (u,v) denotes u+v*omega, omega^2+omega+1=0.
"""

from functools import cache
from itertools import product

from flint import fmpz_mat


def power_traces(real, imag):
    """Traces of powers 2 through 6, using integer matrix multiplication."""
    x, y = real, imag
    results = {}
    for exponent in range(2, 7):
        if imag is None:
            x = x * real
        else:
            ac = x * real
            bd = y * imag
            cross = (x + y) * (real + imag) - ac - bd
            x, y = ac - bd, cross - bd
            assert sum(y[i, i] for i in range(y.nrows())) == 0
        results[exponent] = int(sum(x[i, i] for i in range(x.nrows())))
    return results


def blocks(n, a, b):
    """Build sector blocks of the transfer, with or without a spatial twist.

    Spatial divergence-free momenta are plaquette boundaries plus the two
    straight cycles with coefficients alpha and gamma. Fix the plaquette
    at (n-1,1) to zero. Differences have three lifts to a plaquette field.
    """
    assert n in (2, 3) and a > b >= 0
    size = 2 * n
    labels = [k + (0,) for k in product(range(3), repeat=size - 1)]
    count = len(labels)
    normal = fmpz_mat(count, count)
    real = fmpz_mat(count, count)
    imag = fmpz_mat(count, count)
    coeff = (a, b, b)

    @cache
    def spatial(diff):
        weights = []
        for lift in range(3):
            value = 1
            for entry in diff:
                value *= coeff[(entry + lift) % 3]
            weights.append(value)
        return sum(weights), weights[0] - weights[2], weights[1] - weights[2]

    for row, u in enumerate(labels):
        for col, v in enumerate(labels):
            diff = tuple((i - j) % 3 for i, j in zip(u, v))
            normal[row, col], real[row, col], imag[row, col] = spatial(diff)

    def temporal(k, alpha, gamma):
        value = 1
        for x, y in product(range(n), range(2)):
            pos = 2 * x + y
            px = k[pos] - k[2 * x + (1 - y)] + alpha * (y == 0)
            py = k[2 * ((x - 1) % n) + y] - k[pos] + gamma * (x == 0)
            value *= coeff[px % 3] * coeff[py % 3]
        return value

    tr = {}
    for alpha, gamma in product(range(3), repeat=2):
        diag = fmpz_mat(count, count)
        for i, k in enumerate(labels):
            diag[i, i] = temporal(k, alpha, gamma)
        tr[alpha, gamma, 0] = power_traces(diag * normal, None)
        tr[alpha, gamma, 1] = power_traces(diag * real, diag * imag)
    return tr


def run(a, b):
    tr = {n: blocks(n, a, b) for n in (2, 3)}

    def trace(n, t, alpha, gamma, spatial=0):
        return tr[n][alpha % 3, gamma, spatial][t]

    def projected(n, t, alpha, spatial=0):
        return sum(trace(n, t, alpha, g, spatial) for g in range(3))

    def seam(n, t, alpha):
        # A second temporal seam in the length-2 direction.
        z0, z1, z2 = [trace(n, t, alpha, g) for g in range(3)]
        assert z1 == z2
        return z0 - z1

    for n, t, u, v, s in product((2, 3), range(2, 7), range(3), range(3), range(2)):
        z = trace(n, t, u, v, s)
        assert 0 <= z <= (a + 2 * b) ** (6 * n * t)
        if b == 0:
            assert z == int(u == v == 0) * a ** (6 * n * t)
    for n, alpha, t in product((2, 3), range(3), (3, 4, 5)):
        assert projected(n, t, alpha) ** 2 <= (
            projected(n, t - 1, alpha) * projected(n, t + 1, alpha)
        )
    tests = missing = misplaced = 0
    for n, t, alpha in product((2, 3), (2, 3), range(3)):
        assert projected(n, t, alpha) == projected(t, n, -alpha)
        target = seam(n, t, alpha)
        assert target == projected(t, n, -alpha, spatial=1) >= 0
        missing += target != projected(t, n, -alpha)
        misplaced += target != seam(t, n, -alpha)
        tests += 1
    assert (missing, misplaced) == ((12, 6) if b else (0, 0))
    print("a,b", a, b, "pairs", tests, "wrong/omitted", missing, "wrong/temporal", misplaced)
    print("n=2 t=3 psi=1", projected(2, 3, 1), seam(2, 3, 1), seam(3, 2, 2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for parameters in [(1, 0), (3, 1), (5, 4)]:
        run(*parameters)
