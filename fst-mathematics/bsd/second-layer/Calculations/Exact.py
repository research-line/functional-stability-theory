"""Independent arithmetic verification in Z[z]/Phi_125. z a primitive 125th root."""

from flint import fmpz_poly as P
from pathlib import Path
import json
from math import isqrt

if not __debug__:
    raise SystemExit("Enable assertions")
X = P([0, 1])
Phi = sum(X ** (25 * j) for j in range(5))


def mon(a):
    return X ** (a % 125) % Phi


def period(j, m=125):
    return sum(mon(125 // m * pow(2, j + l * (m // 5), m)) for l in range(4)) % Phi


def basis(j):
    return [P([1])] + [period(j + i, 25) for i in range(4)] + [period(j + i) for i in range(20)]


def cm(j):
    v = json.loads(Path("Vector.json").read_text())
    assert len(v) == 3 and all(len(r) == 25 for r in v)
    b = basis(j)
    return tuple(sum(t * r[i] for i, t in enumerate(b)) % Phi for r in v)


def cir(j):
    a = pow(2, j, 125)
    return (mon(a) + mon(-a)) * (mon(57 * a) + mon(-57 * a)) % Phi


def relative_norm(r):
    # b^2=2b+3u; bu=2u+6; u^2=2b.
    a, b, c = r
    v = a + 2 * b
    return (
        a * (v * v - 2 * c * (3 * b + 2 * c))
        - 6 * c * (b * v - 2 * c * c)
        + 6 * b * (b * (3 * b + 2 * c) - v * c)
    ) % Phi


def aut(w, i):
    a = pow(2, i, 125)
    return sum((mon(j * a) * v for j, v in enumerate(w)), P([])) % Phi


def check():
    w = cm(0)
    assert all(aut(v, 25) == v for v in [*w, cir(0)])
    for i in range(1, 25):
        assert tuple(aut(v, i) for v in w) == cm(i)
        assert cir(i) == aut(cir(0), i)
    print("relative norms", Phi.resultant(relative_norm(w)), Phi.resultant(cir(0)))
    assert abs(Phi.resultant(relative_norm(w))) == abs(Phi.resultant(cir(0))) == 1
    print("new coordinates", [len(str(max(abs(int(x)) for x in v))) for v in w])


def vector(v):
    return sum(1 << j for j, x in enumerate(v) if x)


def test_ranks():
    # Test the 20 new conjugates from each family modulo square classes,
    # after applying sigma^5-1 to kill the entire old field.
    piv = {}

    def add(x):
        while x:
            j = x.bit_length() - 1
            if j in piv:
                x ^= piv[j]
            else:
                piv[j] = x
                break

    for p in (251, 751, 2251, 3001, 3251, 4001, 4751, 5501, 7001, 7751, 8251):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        z = next(t for r in range(2, p) if pow(t := pow(r, (p - 1) // 125, p), 25, p) != 1)
        assert pow(z, 125, p) == 1
        roots = [i for i in range(p) if (i * (i - 2) ** 2 - 18) % p == 0]
        if not roots:
            continue

        def sign(a):
            k = pow(int(a) % p, (p - 1) // 2, p)
            assert k in (1, p - 1)
            return k == p - 1

        a, b, c = cm(0)
        x = cir(0)
        for t in roots:
            u = t * (t - 2) * pow(3, -1, p) % p
            g = a + b * t + c * u
            for j in range(25):
                z1 = pow(z, pow(2, j, 125), p)
                v = [sign(h(pow(z1, pow(2, i, 125), p))) for h in (x, g) for i in range(25)]
                add(vector([v[k + i] ^ v[k + (i + 5) % 25] for k in (0, 25) for i in range(20)]))
        print("prime", p, "root", z, "cubic", roots, "rank", len(piv))
        if len(piv) == 40:
            break
    return len(piv)


if __name__ == "__main__":
    check()
    r = test_ranks()
    print("new rank", r)
    assert r == 40
