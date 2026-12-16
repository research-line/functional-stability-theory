"""An explicit realization of the incidence tables, checked modulo 65537.

The input scalars are specified over Q. Coprimality after reduction at
unchanged degrees certifies coprimality over Q. No point-count heuristic.
All polynomials are in increasing order of degree. Python 3.10+.
"""
from math import isqrt
import Verify68 as V

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
P = 65537
assert all(P % i for i in range(2, isqrt(P)+1))


def reduce_coeffs(values):
    out = [x % P for x in values]
    while out and out[-1] == 0:
        out.pop()
    return tuple(out)


def derivative(a):
    return reduce_coeffs(k*x for k, x in enumerate(a) if k)


def scale(a, c):
    return reduce_coeffs(c*x for x in a)


def subtract(a, b):
    return reduce_coeffs((a[i] if i < len(a) else 0)-(b[i] if i < len(b) else 0)
                         for i in range(max(len(a), len(b))))


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return reduce_coeffs(out)


def evaluate(a, x):
    return sum(c*pow(x, i, P) for i, c in enumerate(a)) % P


def coprime(a, b):
    while b:
        inv = pow(b[-1], -1, P)
        while len(a) >= len(b):
            term = (0,)*(len(a)-len(b)) + scale(b, a[-1]*inv)
            a = subtract(a, term)
        a, b = b, a
    return len(a) == 1


def check(rows, order, mark, degrees):
    # Index factors and slots from zero in this program.
    # Within each factor send the marked slot to value 1, the other
    # two slots in increasing order to 0 and infinity.
    counts = [n for n, _ in rows]
    patterns = [tag.split() for _, tag in rows]
    polys = {}
    next_root = 1
    outputs = {}
    for h, row in enumerate(patterns):
        hits = [i for i in order if row[i][mark[i]] != '0']
        if hits:
            assert len(hits) == 1 and row[hits[0]][mark[hits[0]]] == '1'
            outputs.setdefault(hits[0], []).append(h)
            continue
        a = (1,)
        for _ in range(counts[h]):
            a = mul(a, reduce_coeffs([-next_root, 1]))
            next_root += 1
        polys[h] = a
    assert next_root == 31
    print("free points", next_root-1)
    images = []
    for k, i in enumerate(order):
        def form(slot):
            a = (1,)
            for h, row in enumerate(patterns):
                for _ in range(int(row[i][slot])):
                    a = mul(a, polys[h])
            return a
        z, d = [form(j) for j in range(3) if j != mark[i]]
        assert len(z) == len(d) == degrees[i]+1
        assert coprime(z, d)
        # Force the isolated marked point on the first factor to be s=0.
        # Over Q the scalar is d(0)/z(0). For the next two stages use 2,3.
        if k == 0:
            assert d[0] and z[0]
            nz, nd = scale(z, d[0]), scale(d, z[0])
        else:
            nz, nd = scale(z, k+1), d
        root = subtract(nz, nd)
        assert len(root) == degrees[i]+1 and coprime(root, derivative(root))
        assert all(coprime(root, a) for a in polys.values())
        if k == 0:
            q, singleton = outputs[i]
            assert counts[singleton] == 1 and root[0] == 0 and root[1]
            polys[singleton], polys[q] = (0, 1), root[1:]
        else:
            q, = outputs[i]
            polys[q] = root
        # Evaluation at s0=-1. Neither a pole nor a marked point is allowed.
        assert all(evaluate(v, -1) != 0 for v in (nz, nd, root))
        images.append(evaluate(nz, -1)*pow(evaluate(nd, -1), -1, P) % P)
    assert len(polys) == len(rows)
    for h in range(len(rows)):
        assert len(polys[h]) == counts[h]+1
        assert coprime(polys[h], derivative(polys[h]))
        for j in range(h):
            assert coprime(polys[h], polys[j])
    assert sum(counts) == 75
    assert images == {(0, 1, 2): [11245, 28327, 34564],
                      (0, 2, 1): [61404, 13715, 14190]}[order]
    print("degrees in factor order", degrees, "images in build order", images,
          "distinct geometric places", sum(counts))


if __name__ == "__main__":
    check(V.left+V.extra, (0, 1, 2), (0, 0, 0), (5, 18, 22))
    check(V.right+V.extra, (0, 2, 1), (1, 2, 1), (4, 22, 19))
    print("PASS")
