"""Smith invariants from weighted elimination of a universal matrix.
Python 3.10+ standard library. Run in this directory with control.json.
Only admissible fundamental-discriminant valuations: at 2 these are 0, 2, 3.
Local tests use -p**e solely as a placeholder for the valuation e.
The two input tables were made earlier in the full ambient tensor lattice.
No input data are used by the routine smith()."""

import json
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache as memo
from itertools import combinations
from math import comb
from pathlib import Path


@memo(None)
def vp(n, p):
    assert isinstance(n, int) and n != 0
    a = abs(n)
    k = 0
    while not a % p:
        a //= p
        k += 1
    return k


def primes(x):
    k = 2
    while k * k <= x:
        if x % k == 0:
            yield k
            while x % k == 0:
                x //= k
        k += 1
    if x > 1:
        yield x


@memo(None)
def universal(m, alt):
    assert m > 0 and m % 2 == 0
    marked = []
    table = []
    for mask in range(1 << m):
        free = []
        arcs = []
        for i in reversed(range(m)):
            if (mask >> i) & 1:
                if not free:
                    break
                arcs.append((i, free.pop(0 if alt else -1), 1))
            else:
                free.append(i)
        else:
            assert len(free) % 2 == 0
            while free:
                i = free.pop()
                arcs.append((i, free.pop(0 if alt else -1), 0))
            marked.append(mask)
            # Negative eigenline encoded by bit 1. U selects its right endpoint.
            # For T: the difference of the two words, left minus right.
            row = {0: 1}
            for i, l, change in arcs:
                tmp = {t | (1 << l): (-c if change else c) for t, c in row.items()}
                if change:
                    tmp.update({t | (1 << i): c for t, c in row.items()})
                row = tmp
            assert all(t.bit_count() == m // 2 for t in row)
            table.append(row)
    full = (1 << m) - 1
    assert len(table) == comb(m, m // 2)
    C = tuple(tuple(sum(c * b.get(full ^ t, 0) for t, c in a.items()) for b in table) for a in table)
    return tuple(marked), C


def local(D, f, p, alt=False, trace=False):
    m = len(f)
    S, C = universal(m, alt)
    rank = len(S)
    b = sorted(2 * vp(int(t), p) + vp(abs(D), p) for t in f)
    B = sum(b)
    weights = [sum(v for k, v in enumerate(b) if mask >> k & 1) for mask in S]
    # Rational elimination is carried out only on C. Variable weights are kept separately.
    M = [{j: F(x) for j, x in enumerate(r) if x} for r in C]
    I = set(range(rank))
    J = set(I)
    out = []
    ind = []
    for h in range(rank):
        w, i, j = min(
            (B - weights[a] - weights[c] + 2 * (vp(v.numerator, p) - vp(v.denominator, p)), a, c)
            for a in I
            for c, v in M[a].items()
        )
        assert w % 2 == 0 and w >= 0 and (not out or w >= 2 * out[-1])
        out.append(w // 2)
        ind.append((i, j))
        I.remove(i)
        J.remove(j)
        pivot = M[i].pop(j)
        for a in I:
            if j not in M[a]:
                continue
            u = M[a].pop(j) / pivot
            for c, v in M[i].items():
                t = M[a].get(c, 0) - u * v
                if t:
                    M[a][c] = t
                else:
                    M[a].pop(c, None)
        assert not I or all(set(M[a]) <= J for a in I)
    assert 2 * sum(out) == rank * B - 2 * sum(weights)
    return (out, ind) if trace else out


def smith(D, f, alt=False):
    assert D < 0 and f and all(isinstance(t, int) and t > 0 for t in f)
    e = [1] * comb(len(f), len(f) // 2)
    for p in sorted(set(primes(abs(D))).union(*(set(primes(v)) for v in f))):
        for i, v in enumerate(local(D, f, p, alt)):
            e[i] *= p**v
    return e


def generic(D, f, p):
    b = sorted(2 * vp(int(t), p) + vp(abs(D), p) for t in f)
    W = universal(len(f), False)[0]
    return sorted(sum(b) // 2 - sum(val for k, val in enumerate(b) if mask >> k & 1) for mask in W)


def tests():
    generic_checks = 0
    bad = []
    for m in (2, 4, 6, 8, 10):
        for p in (2, 3, 5, 7, 11, 13):
            if p <= m:
                D = -7 if p != 7 else -3
                f = [1] * (m - p) + [p] * p
                expected = generic(D, f, p)
                got = local(D, f, p)
                t = sum(s > 0 for s in (mask >> (m - p) for mask in universal(m, False)[0]))
                alt = sum(got[:t]) - sum(expected[:t])
                d = sum(comb(m - p, m // 2 - a) for a in range(1, p) if 0 <= m // 2 - a <= m - p)
                assert alt == d > 0 and sorted(got) == got and sum(got) == sum(expected)
                bad.append((m, p, t, alt))
            else:
                for f in [
                    [1] * m,
                    [p ** (i % 4) for i in range(m)],
                    [p ** (2**i) for i in range(m)] if m <= 6 else [p ** (i // 2) for i in range(m)],
                ]:
                    for e in (0, 1):
                        want = generic(-(p**e), f, p)
                        got = local(-(p**e), f, p)
                        assert got == want, (m, p, f, got, want)
                        generic_checks += 1
    print("large prime tests", generic_checks, "small prime witnesses", bad, flush=True)
    return {"large": generic_checks, "obstructions": bad}


def check():
    C = json.loads((Path(__file__).parent / "control.json").read_text(encoding="utf-8-sig"))
    stat = {}
    for part in ("principal", "ideals"):
        for i, row in enumerate(C[part]):
            a = smith(row["D"], row["f"])
            b = smith(row["D"], row["f"], True)
            assert a == b == list(map(int, row["smith"])), (part, i, a, b, row)
        stat[part] = len(C[part])
    print("full Smith lists confirmed", stat, flush=True)
    records = []
    for D, f in [
        (-4, [1, 1, 2, 3]),
        (-20, [1, 2, 3, 4]),
        (-3, [1] * 8),
        (-23, [6, 10, 14, 15, 21, 35]),
        (-3, [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
        (-4, [1, 1, 1, 2, 2, 4, 4, 8, 16, 32]),
    ]:
        v = smith(D, f)
        assert v == smith(D, list(reversed(f)), True)
        item = {
            "D": D,
            "f": f,
            "rank": len(v),
            "smith_frequency": sorted(Counter(v).items()),
            "exponent": v[-1],
        }
        records.append(item)
        print(item, flush=True)
    tests = 0
    # Ties, unramified and ramified valuations in all admissible dyadic types.
    for j in (1, 2, 3):
        for p in (2, 3, 5, 7):
            for e in (0, 2, 3) if p == 2 else (0, 1):
                for a in combinations(list(range(2 * j + 3)), 2 * j):
                    b = [q - i for i, q in enumerate(a)]
                    f = [p**v for v in b]
                    # local() only needs the valuations, not a global discriminant.
                    r = local(-(p**e), f, p)
                    assert r == local(-(p**e), f, p, True)
                    tests += 1
    print("additional local profiles", tests)
    return {"control": stat, "local_profiles": tests, "examples": records}


if __name__ == "__main__":
    print(json.dumps({"validation": check(), "threshold": tests()}, sort_keys=True, ensure_ascii=False))
