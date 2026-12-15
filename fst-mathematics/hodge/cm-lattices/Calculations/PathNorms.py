"""Verify the diagonal path norms and suffix determinants exactly.
Python 3.10+ standard library. Run next to Smithfaktoren.py.
"""

import json
from fractions import Fraction as F
from math import comb

from Smithfaktoren import universal


def norm(mask, m):
    h = 0
    z = F(1)
    for i in reversed(range(m)):
        if mask >> i & 1:
            z *= F(h + 1, h)
            h -= 1
        else:
            h += 1
    return z / comb(h, h // 2)


def main():
    out = []
    for m in (2, 4, 6, 8, 10):
        for alt in (False, True):
            marks, matrix = universal(m, alt)

            def heights(mask, m=m):
                return tuple((mask >> (m - i)).bit_count() for i in range(1, m + 1))

            ids = sorted(range(len(marks)), key=lambda j: heights(marks[j]), reverse=True)
            # Signed complement Gram matrix, with one rational pivot per path.
            # The complement is an orthogonal involution diagonal on the paths.
            work = [{j: F(v) for j, v in enumerate(row) if v} for row in matrix]
            for i in ids:
                v = work[i][i]
                assert abs(v) == norm(marks[i], m), (m, marks[i], v)
                for k in ids:
                    if k == i or i not in work[k]:
                        continue
                    a = work[k][i] / v
                    for j, t in work[i].items():
                        new = work[k].get(j, 0) - a * t
                        if new:
                            work[k][j] = new
                        else:
                            work[k].pop(j, None)
                work[i] = {}
            steps = 0
            for t in range(1, m + 1):
                for b in range(1, t // 2 + 1):
                    D = F(1)
                    for S in marks:
                        if (S >> (m - t)).bit_count() >= b:
                            D *= norm(S, m)
                    assert D.denominator == 1
                    steps += 1
            out.append((m, alt, len(ids), steps))
    print(json.dumps({"paths": sum(r[2] for r in out), "cuts": sum(r[3] for r in out), "details": out}))


if __name__ == "__main__":
    main()
