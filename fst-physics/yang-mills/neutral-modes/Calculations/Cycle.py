"""The quotient observable, cyclic shifts and nonzero remainders."""

from itertools import product
from math import gcd


def orbit(m, b, z):
    h = m // b

    def value(x, i):
        r, j = divmod(i, m)
        return (x[j] + r * z) % b

    count, lowest, steady, bad = 0, m, 0, 0
    hist = [0] * (m + 1)
    for tail in product(range(b), repeat=m - 1):
        x = (0,) + tail
        a = [(value(x, i + h) - x[i]) % b for i in range(m)]
        count += 1
        if all(a[(i + h) % m] == a[i] for i in range(m)):
            steady += 1
        jumps = 0
        for offset in range(m):
            vals = [a[(offset + j * h) % m] for j in range(b)]
            target = (value(x, offset + b * h) - value(x, offset)) % b
            assert sum(vals) % b == target
            if target != 0:
                assert len(set(vals)) >= 2
                jumps += 1
            else:
                bad += 1
        hist[jumps] += 1
        lowest = min(lowest, jumps)
        # When b divides m, q divisible by b iff the translation phase is one.
        if m % b == 0:
            assert all((q % b == 0) == ((q * h) % m == 0) for q in range(m))
            assert jumps == (m if z != 0 else 0)
    assert sum(hist) == count == b ** (m - 1)
    assert count * m - bad == sum(j * n for j, n in enumerate(hist))
    assert lowest == next(j for j, n in enumerate(hist) if n > 0)
    if m % b == 0:
        assert lowest == (m if z != 0 else 0)
        assert (steady == 0) == (z != 0)
    print(
        "circle,alphabet,twist",
        m,
        b,
        z,
        "fields",
        count,
        "shift invariant",
        steady,
        "zero products (additive)",
        bad,
        "min nonzero origins",
        lowest,
    )


for case in (
    (8, 2, 1),
    (12, 2, 1),
    (8, 3, 1),
    (8, 4, 1),
    (8, 4, 2),
    (8, 4, 0),
    (4, 3, 2),
):
    orbit(*case)

# Powers of a nonzero frequency cycle through exactly its order.
total = 0
for m in range(4, 257, 4):
    for q in range(1, m // 2):
        d = m // gcd(q, m)
        modes = [j * q % m for j in range(1, d)]
        assert len(set(modes)) == d - 1 and 0 not in modes and q * d >= m
        total += 1
print("nonzero frequency progressions", total)
