"""Two elementary tests in the field of order 2^100, via bit arithmetic."""

from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable assertions")

PHI = sum(1 << (25 * i) for i in range(5))


def rem(f):
    while f.bit_length() > 100:
        f ^= PHI << (f.bit_length() - 101)
    return f


def mul(a, b):
    f = 0
    while b:
        if b & 1:
            f ^= a
        b >>= 1
        a <<= 1
    return rem(f)


def frob(x, n):
    for _ in range(n):
        x = mul(x, x)
    return x


def period(i, m):
    return rem(sum(1 << ((125 // m) * pow(2, i + r * (m // 5), m)) for r in range(4)))


def check():
    for m in (25, 125):
        assert next(i for i in range(1, 101) if pow(2, i, m) == 1) == 4 * m // 5
    basis = [1] + [period(i, 25) for i in range(4)] + [period(i, 125) for i in range(20)]
    rows = json.loads(Path(__file__).with_name("Vector.json").read_text())
    values = []
    for row in rows:
        a = 0
        for i, v in enumerate(row):
            if v % 2:
                a ^= basis[i]
        assert frob(a, 25) == a
        values.append(a)
    a, b, _ = values
    d = mul(frob(b, 5), a) ^ mul(b, frob(a, 5))
    assert a and d & 1
    print("B^32 A + B A^32, low bit", d & 1, "full value", hex(d))
    test = []
    for i in (0, 5):
        a, b = pow(2, i, 125), pow(2, i + 25, 125)
        neg = (125 < 4 * a < 375) != (125 < 4 * b < 375)
        print("embedding", i, "residues", a, b, "negative", neg)
        test.append(neg)
    assert test == [True, False]


if __name__ == "__main__":
    check()
