"""Ordinary prime, splitting in the auxiliary fields and local point counts."""

from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

Q = 2318249
N = 2724
PRIMES = (2, 3, 5, 227, 601, 839, Q)


def split(d, p):
    if p == 2:
        return d % 8 == 1
    return pow(d, (p - 1) // 2, p) == 1


def trace(p):
    # At a nodal odd prime the point count of the singular plane cubic,
    # including the node and the point at infinity, gives a_p as well.
    multiplicity = bytearray(p)
    for i in range(p):
        multiplicity[i * i % p] += 1
    return p - sum(multiplicity[(((x - 1) * x - 149) * x + 753) % p] for x in range(p))


def count_mod(p, a, n):
    b, c = 2, a
    for _ in range(n):
        b, c = c, (a * c - p * b) % Q
    return (1 + pow(p, n, Q) - b) % Q


def check():
    for p in PRIMES:
        assert all(p % i for i in range(2, isqrt(p) + 1))
    assert 601 % 4 == 1 and -839 % 4 == 1
    for d in (601, -839):
        for p in (2, 3, 5, 227, Q):
            assert split(d, p)
    assert split(-839, 601) and split(601, 839)
    assert Q % 125 == 124
    aq = trace(Q)
    assert aq == -1126 and aq % Q not in (0, 1)
    print("q", Q, "trace", aq, "order", Q + 1 - aq)
    print("p  residue degree  size mod q  trace  good count mod q")
    for p in (2, 3, 5, 227, 601, 839):
        f = 1 if p == 5 else next(i for i in (1, 5, 25) if pow(p, 4 * i, 125) == 1)
        size = pow(p, f, Q)
        if p == 2:
            assert f == 25 and size != Q - 1
            print(p, f, size, "tame cubic inertia")
            continue
        a = trace(p)
        if p in (3, 227):
            assert f == 25 and size != Q - 1 and a == -1
            print(p, f, size, a, "nonsplit")
        else:
            c = count_mod(p, a, f)
            assert c == {5: 8, 601: 1996641, 839: 1879230}[p]
            print(p, f, size, a, c)
    # Bound for the signed intermediate denominators in Second.cpp.
    assert (2 * 125 * Q**2 + 2) * N < 2**63


if __name__ == "__main__":
    check()
