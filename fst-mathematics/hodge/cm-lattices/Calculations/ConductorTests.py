"""Independent consequences checked against weighted Smith elimination.
Python 3.10+ standard library. Run next to Smithfaktoren.py.
In tests, D=-p**e is a placeholder for the single valuation e.
No claim that all such placeholders are fundamental discriminants.
"""

import json
from collections import Counter
from itertools import combinations_with_replacement
from math import comb

from Smithfaktoren import generic, local, vp


def central_active(b, p):
    w = [z for z in b if z > 0]
    return len(w) < p or (p == 2 and len(w) == 3 and w[0] == w[1])


def choose(n, a):
    return comb(n, a) if 0 <= a <= n else 0


def multiplicity(m, p):
    return sum(choose(m - p, m // 2 - a) for a in range(1, p))


def upper(b, p):
    j = len(b) // 2
    # b stores twice the valuations. See the projector expansion.
    return max((sum(b[-k:]) + 1) // 2 - vp(comb(k, j), p) for k in range(j, 2 * j + 1))


def check_one(p, s, e, counts):
    D = -(p**e)
    f = [p**a for a in s]
    m = len(f)
    b = [2 * a + e for a in s]
    v = [k for k in b if k > 0]
    gen = generic(D, f, p)
    actual = local(D, f, p)
    assert (gen == actual) == central_active(b, p), (b, p, actual, gen)
    assert max(actual) == upper(b, p), (b, p, actual)
    assert sum(actual) == sum(gen)
    dif = 0
    for z, w in zip(actual, gen):
        dif += z - w
        assert dif >= 0
    counts["profiles"] += 1
    counts["exact" if gen == actual else "corrected"] += 1
    if len(v) == p:
        assert v[0] % 2 == 0 or (p == 2 and v[0] >= 3)
        B = sum(b) // 2
        n = multiplicity(m, p)
        part = Counter(gen)
        for i in [B - v[0], B]:
            assert part[i] >= n
            part[i] -= n
        for i in [B - v[0] + 1, B - 1]:
            part[i] += n
        assert sorted(part.elements()) == actual, (b, p, actual, part)
        counts["boundary"] += 1
    if p == 2 and len(v) == 3:
        counts["dyadic_three"] += 1
        counts["dyadic_three_exact"] += int(gen == actual)
    return actual


def main():
    counts = Counter()
    seen = set()

    def trial(prime, powers, v_discriminant):
        key = (prime, tuple(powers), v_discriminant)
        assert key not in seen
        seen.add(key)
        check_one(prime, powers, v_discriminant, counts)

    for m in (2, 4, 6, 8):
        for p in (2, 3, 5, 7):
            for e in (0, 2, 3) if p == 2 else (0, 1):
                for s in combinations_with_replacement(range(5 if m <= 6 else 3), m):
                    trial(p, s, e)
    for m in (8, 10):
        for p in (2, 3, 5, 7):
            # The step-one sequence at (8, 2) is already in the grid above.
            steps = (2, 3) if (m, p) == (8, 2) else (1, 2)
            for q in steps:
                trial(p, [0] * (m - p) + [q * (t + 1) for t in range(p)], 0)
    assert counts["profiles"] == len(seen) == 3076
    examples = []
    for p, s, e in [
        (2, [0, 1, 1, 4], 0),
        (2, [0, 1, 2, 4], 0),
        (3, [0, 2, 4, 7], 0),
        (2, [0, 0], 3),
        (3, [0, 0, 0, 0], 1),
        (5, [0, 1, 2, 3, 4, 5], 0),
    ]:
        f = [p**a for a in s]
        D = -(p**e)
        examples.append({"p": p, "fexp": s, "vD": e, "path": generic(D, f, p), "smith": local(D, f, p)})
    print(json.dumps({"counts": dict(counts), "examples": examples}, sort_keys=True))


if __name__ == "__main__":
    main()
