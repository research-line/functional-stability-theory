"""First derivatives in F_65537[e]/(e**2), computed one column at a time.

Polynomials are always in increasing powers of s. Synthetic division by
s-lambda is performed even when lambda has nonzero first derivative.
Python 3.10+ and standard library only.
"""
import Verify68 as V

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
P = 65537
ZERO = (0, 0)
ONE = (1, 0)


def plus(a, b):
    return ((a[0]+b[0]) % P, (a[1]+b[1]) % P)


def neg(a):
    return (-a[0] % P, -a[1] % P)


def times(a, b):
    return (a[0]*b[0] % P, (a[0]*b[1]+a[1]*b[0]) % P)


def divide(a, b):
    inv = pow(b[0], -1, P)
    c = times(a, (inv, -b[1]*inv*inv % P))
    assert times(b, c) == a
    return c


def mul(a, b):
    out = [ZERO]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] = plus(out[i+j], times(x, y))
    return out


def evaluate(a, x):
    result = ZERO
    for v in reversed(a):
        result = plus(times(result, x), v)
    return result


def quotient(a, x):
    b = [ZERO]*(len(a)-1)
    b[-1] = a[-1]
    for j in range(len(b)-1, 0, -1):
        b[j-1] = plus(a[j], times(x, b[j]))
    assert mul([neg(x), ONE], b) == a
    return b


def column(rows, order, mark, axis):
    lam, u, v = [(x, int(i == axis)) for i, x in enumerate((0, 2, 3))]
    s0 = (P-1, 0)
    pats = [s.split() for n, s in rows]
    polynomials = {}
    reserved = {}
    t = 0
    for j, (n, _) in enumerate(rows):
        if any(pats[j][i][mark[i]] != '0' for i in order):
            k, = [i for i in order if pats[j][i][mark[i]] != '0']
            reserved.setdefault(k, []).append(j)
        else:
            p = [ONE]
            for _ in range(n):
                t += 1
                p = mul(p, [(-t % P, 0), ONE])
            polynomials[j] = p
    assert t == 30
    outputs = []
    for step, i in enumerate(order):
        pair = []
        for slot in range(3):
            if slot == mark[i]:
                continue
            p = [ONE]
            for j, row in enumerate(pats):
                for _ in range(int(row[i][slot])):
                    p = mul(p, polynomials[j])
            pair.append(p)
        z, d = pair
        if step == 0:
            den, num = evaluate(z, lam), evaluate(d, lam)
            assert den[0] and num[0]
        else:
            num, den = (u if step == 1 else v), ONE
        a, b = mul([num], z), mul([den], d)
        assert len(a) == len(b)
        r = [plus(x, neg(y)) for x, y in zip(a, b)]
        assert r[-1][0]
        if step == 0:
            many, single = reserved[i]
            polynomials[single] = [neg(lam), ONE]
            polynomials[many] = quotient(r, lam)
        else:
            j, = reserved[i]
            polynomials[j] = r
        outputs.append(divide(evaluate(a, s0), evaluate(b, s0)))
    return outputs


def jacobian(rows, order, mark, expected):
    cols = [column(rows, order, mark, i) for i in range(3)]
    for c in cols:
        assert [x for x, dx in c] == expected
    matrix = [[cols[j][i][1] for j in range(3)] for i in range(3)]
    assert all(matrix[i][j] == 0 for i in range(3) for j in range(i+1, 3))
    det = V.det(matrix) % P
    assert det != 0
    print("Jacobian in construction order", matrix, "determinant", det)


if __name__ == "__main__":
    jacobian(V.left+V.extra, (0, 1, 2), (0, 0, 0), [11245, 28327, 34564])
    jacobian(V.right+V.extra, (0, 2, 1), (1, 2, 1), [61404, 13715, 14190])
    print("PASS")
