"""The reciprocal columns and the affine product, independently accumulated."""

from collections import Counter
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def binary(poly):
    size = 1 << (poly.bit_length() - 1)

    def mul(a, b):
        s = 0
        while b:
            if b & 1:
                s ^= a
            b >>= 1
            a <<= 1
            if a >= size:
                a ^= poly
        return s

    table = [[mul(i, j) for j in range(size)] for i in range(size)]
    assert all(len(set(row)) == size for row in table[1:])
    return table


E = binary(0b100101)


def mult(x, y, t):
    terms = [0] * (2 * t - 1)
    for i in range(t):
        a = (x >> (5 * i)) & 31
        if a:
            for j in range(t):
                terms[i + j] ^= E[a][(y >> (5 * j)) & 31]
    for i in reversed(range(t, len(terms))):
        terms[i - t] ^= terms[i]
        terms[i - t // 2] ^= terms[i]
    return sum(terms[j] << (5 * j) for j in range(t))


def reciprocal(x, t):
    y = 1
    for bit in reversed(range(5 * t)):
        y = mult(y, y, t)
        if bit:
            y = mult(y, x, t)
    assert mult(x, y, t) == 1
    return y


def scale(x, c, t):
    return sum(E[(x >> (5 * j)) & 31][c] << (5 * j) for j in range(t))


def times_linear(x, A, t):
    s = scale(x, A, t) ^ (x << 5)
    top = s >> (5 * t)
    return (s & ((1 << (5 * t)) - 1)) ^ top ^ (top << (5 * t // 2))


def columns(t, poly):
    Q = binary(poly)
    size = len(Q)
    values = []
    for y, b in product(range(size), repeat=2):
        c = 0
        elt = 1
        for j in range(5):
            c |= ((b & elt).bit_count() & 1) << j
            elt = Q[y][elt]
        values.append(c)
    for A in range(32):
        inv = reciprocal(32 ^ A, t)
        for c in values:
            w = scale(inv, c, t)
            assert times_linear(w, A, t) == c == mult(w, 32 ^ A, t)
            yield A, c, w


def characters():
    vectors = list(columns(2, 0b10011))
    n = len(vectors)
    freq = Counter(w for A, c, w in vectors)
    norms = Counter()
    for a in range(1, 1024):
        S = sum(v * (-1) ** ((a & w).bit_count()) for w, v in freq.items())
        assert 32 * abs(S) <= 9 * n
        norms[S] += 1
    print(
        "characters",
        sum(norms.values()),
        "denominator",
        n,
        "numerator distribution",
        sorted(norms.items()),
    )


def blocks(t, poly, d):
    cols = list(columns(t, poly))
    n = len(cols)
    vals = []
    for tag in range(6):
        lhs = [1] + [0] * d
        rhs = [1] + [0] * d
        for i, (A, c, w) in enumerate(cols):
            bit = tag if tag < 2 else ((13 * i + 37) * (i + tag)) % (19 + tag) < 9
            # Successive unreduced affine factors, independent of the inverses.
            lhs = [
                times_linear(a, A, t) ^ (scale(lhs[j - 1], c, t) if j and bit else 0)
                for j, a in enumerate(lhs)
            ]
            if bit:
                for j in range(d, 0, -1):
                    rhs[j] ^= mult(w, rhs[j - 1], t)
        # Product over all A of (T+A), repeated |Q|^2 times.
        den = 32
        for _ in range(5):
            den = mult(den, den, t)
        den ^= 32
        for _ in range(n.bit_length() - 6):
            den = mult(den, den, t)
        assert den and den == lhs[0]
        assert lhs == [mult(den, z, t) for z in rhs]
        vals.append(lhs[d])
    assert len(set(vals)) >= 2
    print("coordinates", n, "degree", d, "denominator", den, "values", vals)


if __name__ == "__main__":
    characters()
    blocks(6, 0b111, 6)
    blocks(6, 0b1011, 9)
