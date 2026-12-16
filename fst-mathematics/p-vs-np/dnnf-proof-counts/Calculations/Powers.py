"""Independent exact tests for the power sums and the final remainder."""

from itertools import product
from math import factorial


if not __debug__:
    raise RuntimeError("Enable assertions")


def add3(x, y, z, mask):
    return x ^ y ^ z, (((x & y) | (z & (x | y))) << 1) & mask


def step(x, y, mask):
    a, b = x
    c, d = y
    u, v = add3(a, b, c, mask)
    pos = add3(u, v, d, mask)
    u, v = add3(a, b, mask ^ c, mask)
    u, v = add3(u, v, mask ^ d, mask)
    neg = add3(u, v, 2 & mask, mask)
    return pos, neg


def walsh(values, mask):
    arr = [(x & mask, 0) for x in values]
    length = 1
    while length < len(arr):
        for i in range(len(arr)):
            if not (i & length):
                arr[i], arr[i + length] = step(arr[i], arr[i + length], mask)
        length <<= 1
    return [sum(x) & mask for x in arr]


def convolution(u, v):
    size = len(u)
    upper = size * sum(u) * max(v)
    mask = (1 << max(upper.bit_length(), 2)) - 1
    w = walsh([(x * y) & mask for x, y in zip(walsh(u, mask), walsh(v, mask))], mask)
    assert all(t % size == 0 for t in w)
    return [t // size for t in w]


def two_rows():
    count = 0
    for bits in (1, 2, 3, 4):
        mask = (1 << bits) - 1
        for a, b, c, d in product(range(mask + 1), repeat=4):
            pos, neg = step((a, b), (c, d), mask)
            assert all(0 <= z <= mask for z in pos + neg)
            assert (sum(pos) - a - b - c - d) & mask == 0
            assert (sum(neg) - a - b + c + d) & mask == 0
            count += 1
    # In characteristic two the empty list and [1,1] have identical
    # positive power sums but different degree-two elementary functions.
    assert sum([1, 1]) % 2 == 0 and 1 * 1 % 2 == 1
    print("two-row butterflies", count, "signs checked", 2 * count)


def base(poly):
    size = 1 << (poly.bit_length() - 1)

    def mul(x, y):
        r = 0
        while y:
            if y & 1:
                r ^= x
            x <<= 1
            if x >= size:
                x ^= poly
            y >>= 1
        return r

    M = [[mul(x, y) for y in range(size)] for x in range(size)]
    assert all(len(set(r)) == size for r in M[1:])
    return M


def run(epoly, qpoly, d, t, tags, cube=0):
    E, Q = base(epoly), base(qpoly)
    A, q = len(E), len(Q)
    a = A.bit_length() - 1
    assert a % 2 == 1 and d < A and d <= q * q
    n = A * q * q

    def mul(x, y):
        u, v = x % A, x // A
        r, s = y % A, y // A
        h = E[v][s]
        return (E[u][r] ^ h) + A * (E[u][s] ^ E[v][r] ^ h)

    def power(x, exponent):
        r = 1
        while exponent:
            if exponent & 1:
                r = mul(r, x)
            x = mul(x, x)
            exponent >>= 1
        return r

    def inv(x):
        r = power(x, A * A - 2)
        assert mul(x, r) == 1
        return r

    def reduce_y(v):
        for j in range(len(v) - 1, t - 1, -1):
            v[j - t] ^= v[j]
            v[j - t // 2] ^= v[j]
        return (v + [0] * t)[:t]

    def times_affine(vec, alpha):
        return reduce_y(
            [mul(elt, alpha) ^ prev for elt, prev in zip(vec + [0], [0] + vec)]
        )

    column = []
    for y, b in product(range(q), repeat=2):
        v, c = 1, 0
        for j in range(a):
            c += ((b & v).bit_count() & 1) << j
            v = Q[v][y]
        column.append(c)

    def direct(bits):
        z = [[1] + [0] * (t - 1)] + [[0] * t for _ in range(d)]
        for i, bit in enumerate(bits):
            for j in reversed(range(d + 1)):
                row = times_affine(z[j], i // (q * q))
                if bit and j:
                    row = [x ^ E[y][column[i % (q * q)]] for x, y in zip(row, z[j - 1])]
                z[j] = row
        return z[d]

    D = factorial(d)
    denominator = D**d
    shift = (denominator & -denominator).bit_length() - 1
    B = (denominator * (n * (2 * a) ** 2) ** d).bit_length()
    sep = 2 * d * (a - 1) + 1
    digit = {(j, i): 1 << ((j * sep + i) * B) for j in range(2) for i in range(a)}

    def pack(x):
        return sum(digit[j, i] for j, i in digit if (x >> (j * a + i)) & 1)

    packed = list(map(pack, column))

    def unpack(x):
        r = 0
        for j in range(d + 1):
            for i in range(sep):
                if (x >> ((j * sep + i) * B)) & 1:
                    r ^= mul(power(A, j), power(2, i))
        assert x.bit_length() <= (d + 1) * sep * B
        return r

    def via_powers(powers):
        poly = [1] + [0] * d
        for s, z in enumerate(powers, 1):
            step_poly = [0] * (d + 1)
            for j in range(d // s + 1):
                num, rem = divmod(D, s**j * factorial(j))
                assert rem == 0
                step_poly[s * j] = num * ((-1) ** (s + 1) * z) ** j
            poly = [
                sum(poly[k] * step_poly[i - k] for k in range(i + 1))
                for i in range(d + 1)
            ]
        return poly[d]

    # A weight is the reduction modulo the cyclotomic polynomial
    # of one Lagrange basis vector after restoring R^(q^2-d).
    def times_r(v, c):
        row = [mul(x, c) for x in v] + [0] * A
        for i, x in enumerate(v):
            row[i + 1] ^= x
            row[i + A] ^= x
        return reduce_y(row)

    points = []
    for b in range(1, d + 1):
        den = 1
        for c in range(1, d + 1):
            if c != b:
                den = mul(den, b ^ c)
        for alpha in range(A):
            p = b * A + alpha
            assert power(p, A) ^ p == b
            z = [power(p, A - 1 - i) for i in range(A)]
            z[0] ^= 1
            w = reduce_y(z)
            for c in range(1, d + 1):
                if c != b:
                    w = times_r(w, c)
            for i in range(q * q - d):
                w = times_r(w, 0)
            factor = mul(power(b, d), inv(den))
            points.append([mul(x, factor) for x in w])

    def inputs():
        for tag in tags:
            if tag < 2:
                yield [tag] * n
            elif tag == 2:
                yield [int(i == 3) for i in range(n)]
            else:
                yield [
                    int(((41 * i + 17) * (i + tag)) % (23 + tag) < 13) for i in range(n)
                ]
        for word in range(1 << cube if cube else 0):
            yield [(word >> (i // 4)) & 1 if i % 4 == 3 else 0 for i in range(n)]

    T = 0
    for bits in inputs():
        dest = [0] * t
        groups = [
            [j for j in range(q * q) if bits[i * q * q + j] and column[j]]
            for i in range(A)
        ]
        U = [
            [sum(packed[j] ** s for j in group) for group in groups]
            for s in range(1, d + 1)
        ]
        for b in range(1, d + 1):
            ker = [inv(b * A + r) for r in range(A)]
            pk = list(map(pack, ker))
            P = [convolution(row, [x**s for x in pk]) for s, row in enumerate(U, 1)]
            for alpha in range(A):
                lifted = [
                    packed[k] * pk[alpha ^ i] for i, g in enumerate(groups) for k in g
                ]
                raw = [
                    mul(column[k], ker[alpha ^ i])
                    for i, g in enumerate(groups)
                    for k in g
                ]
                vals = [row[alpha] for row in P]
                assert vals == [sum(x**s for x in lifted) for s in range(1, d + 1)]
                num = via_powers(vals)
                trial = [1] + [0] * d
                ref = [1] + [0] * d
                for c, z in zip(lifted, raw):
                    for j in range(d, 0, -1):
                        trial[j] += c * trial[j - 1]
                        ref[j] ^= mul(z, ref[j - 1])
                assert num == denominator * trial[-1]
                e = unpack(num >> shift)
                assert e == ref[-1]
                weight = points[(b - 1) * A + alpha]
                dest = [x ^ mul(e, w) for x, w in zip(dest, weight)]
        assert all(x < A for x in dest)
        assert dest == direct(bits)
        T += 1
    print(
        "a,q,d,t",
        a,
        q,
        d,
        t,
        "inputs",
        T,
        "power sums",
        T * d * d * A,
        "scaled coefficients",
        T * d * A,
        "remainder coordinates",
        T * t,
    )


if __name__ == "__main__":
    two_rows()
    for d in (1, 2, 3, 4):
        run(0b1011, 0b11, d, 2, range(6), cube=8 if d == 2 else 0)
    run(0b100101, 0b111, 3, 6, range(5))
    run(0b100101, 0b111, 6, 6, [4])
