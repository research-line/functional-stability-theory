"""Three exact ways to count bounded rank-one degree. No dependencies."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
from math import gcd, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def partitions(j, r, hi):
    if not r:
        if j == 0:
            yield ()
        return
    for a in range(min(hi, j), -1, -1):
        for l in partitions(j-a, r-1, a):
            yield (a,)+l


def weyl(r, j, d):
    total = sum(prod(Fraction(2*l[i]-2*l[h]+h-i, h-i)
                     for i, h in combinations(range(r), 2))
                for l in partitions(j, r, d))
    assert int(total) == total
    return int(total)


def rank(rows):
    # Fraction-free sparse elimination over Q. Scaling away common factors
    # never removes a nonzero row.
    piv = {}
    for original in rows:
        a = {i:x for i,x in original.items() if x}
        while a:
            i = min(a)
            if i not in piv:
                g = gcd(*a.values())
                piv[i] = {k:v//g for k,v in a.items()}
                break
            b = piv[i]
            x, y = a[i], b[i]
            a = {k:z for k in a.keys() | b.keys()
                 if (z := y*a.get(k, 0) - x*b.get(k, 0))}
    return len(piv)


def weight(w):
    return tuple(sorted(i for pair in w for i in pair))


def conditions(w):
    # X_{ij} -> X_{ij} + T z_i z_j. Keep one row per coefficient
    # of T^h X^m z^u. Choices yielding a repeated monomial add.
    entries = defaultdict(Counter)
    for mask in range(1, 1 << len(w)):
        keep, z = [], []
        for i, pair in enumerate(w):
            if (mask >> i) & 1:
                z.extend(pair)
            else:
                keep.append(pair)
        h = mask.bit_count()
        entries[h][tuple(keep), tuple(sorted(z))] += 1
    return entries


def spectrum(r, j):
    letters = list(combinations_with_replacement(range(r), 2))
    blocks = defaultdict(list)
    for w in combinations_with_replacement(letters, j):
        blocks[weight(w)].append(w)
    out = [0]*(j+1)
    for block in blocks.values():
        by_power = [defaultdict(dict) for _ in out]
        for col, w in enumerate(block):
            for h, row in conditions(w).items():
                for feature, val in row.items():
                    by_power[h][feature][col] = val
        rows = []
        for d in range(j, -1, -1):
            out[d] += len(block)-rank(rows)
            rows.extend(by_power[d].values())
    return out


def minors(r):
    for s in range(1, r+1):
        ids = list(combinations(range(r), s))
        for I, J in combinations_with_replacement(ids, 2):
            out = Counter()
            for v in permutations(J):
                inv = sum(x > y for i,x in enumerate(v) for y in v[i+1:])
                w = tuple(sorted(tuple(sorted(e)) for e in zip(I, v)))
                out[w] += (-1)**inv
            yield {w:c for w,c in out.items() if c}


def multiplied(p, q):
    out = Counter()
    for x, a in p.items():
        for y, b in q.items():
            out[tuple(sorted(x+y))] += a*b
    return {w:c for w,c in out.items() if c}


def products(r, j):
    # Directly span by products of minors of total size j. Do not rely
    # on representation theory to calculate these ranks.
    m = list(minors(r))
    s = [len(next(iter(p))) for p in m]
    blocks = defaultdict(list)
    out = []
    for d in range(j+1):
        for I in combinations_with_replacement(range(len(m)), d):
            if sum(s[i] for i in I) != j:
                continue
            p = {():1}
            for i in I:
                p = multiplied(p, m[i])
            w = weight(next(iter(p)))
            assert all(weight(z) == w for z in p)
            blocks[w].append(p)
        out.append(sum(rank(a) for a in blocks.values()))
    return out


def main():
    count = direct = 0
    for r, top in enumerate((8, 8, 7, 6, 4), start=1):
        for j in range(top+1):
            calc = spectrum(r, j)
            theory = [weyl(r, j, d) for d in range(j+1)]
            assert calc == theory, (r, j, calc, theory)
            count += j+1
            if (r <= 3 and j <= 5) or (r == 4 and j <= 3):
                assert calc == products(r, j)
                direct += j+1
            print("r", r, "degree", j, "dimensions", *calc)
    print("conditions versus Weyl", count)
    print("also versus products", direct)
    print("all sizes for d=1", [sum(weyl(r,j,1) for j in range(r+1))
                               for r in range(1,9)])


if __name__ == "__main__":
    main()
