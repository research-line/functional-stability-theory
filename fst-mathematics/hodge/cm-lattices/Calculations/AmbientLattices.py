"""Independent ambient-lattice check, using python-flint 0.9.0.
No eigenword splitting, divisor products or path matrices in ambient().
Run next to Smithfaktoren.py, control.json, ideal_indices.json.
"""

import itertools
import json
from collections import Counter
from math import comb, gcd, lcm, prod
from pathlib import Path

from flint import fmpz_mat as Matrix


def pullback(D, f, h):
    # Period ideal (h, b + f*tau). Columns on homology become rows here.
    t = D % 2
    n = (t * t - D) // 4
    b = next(x for x in range(h) if not (x * x + t * f * x + n * f * f) % h)
    q = (b * b + t * f * b + n * f * f) // h
    assert h == 1 or (h in (2, 3) and f % h and abs(D) * f * f > 4 * h)
    assert gcd(h, q, 2 * b + t * f) == 1
    assert -b * (b + f * t) + h * q == n * f * f
    return ((-b, h), (-q, b + f * t))


def ambient(D, f, ideals):
    """Saturated kernel of the centred CM action in a period basis."""
    m = len(f)
    assert m == len(ideals) and m % 2 == 0
    size = 1 << m
    r = comb(m, m // 2)
    ops = [pullback(D, x, h) for x, h in zip(f, ideals)]
    d = lcm(*f)
    Z = Matrix(size, size)
    # Row t is the image of the t-th tensor basis vector, hence row relations.
    for t in range(size):
        for i, A in enumerate(ops):
            c = (t >> i) & 1
            Z[t, t] += d * (2 * A[c][c] - (D % 2) * f[i]) // f[i]
            Z[t, t ^ (1 << i)] += d * 2 * A[1 - c][c] // f[i]
    N, dim = Z.transpose().nullspace()
    assert dim == r
    rows = []
    for i in range(r):
        row = [int(N[j, i]) for j in range(size)]
        g = gcd(*row)
        assert g
        rows.append([x // g for x in row])
    V = Matrix(rows)
    assert V * Z == Matrix(r, size)
    # Columns generate C Z^r. Then the rows of C^-1 V span the saturated kernel.
    H = V.transpose().hnf()
    C = Matrix([[H[j, i] for j in range(r)] for i in range(r)])
    Q = C.solve(V)
    M = Matrix([[int(Q[i, j]) for j in range(size)] for i in range(r)])
    assert C * M == V
    M = M.lll()
    assert M * Z == Matrix(r, size)
    test = M.transpose().hnf()
    assert all(test[i, i] == 1 for i in range(r))
    J = Matrix([[(-1) ** j.bit_count() * M[i, size - 1 - j] for j in range(size)] for i in range(r)])
    G = M * J.transpose()
    assert G == G.transpose()
    S = G.snf()
    assert S.is_snf()
    factors = [abs(int(S[i, i])) for i in range(r)]
    assert factors[0] and all(not b % a for a, b in itertools.pairwise(factors))
    assert prod(factors) == abs(G.det())
    return factors


def main():
    from Smithfaktoren import smith

    folder = Path(__file__).parent
    controls = json.loads((folder / "control.json").read_text(encoding="utf-8-sig"))
    indices = json.loads((folder / "ideal_indices.json").read_text(encoding="utf-8-sig"))
    assert len(indices) == len(controls["ideals"])
    seen = 0
    for part, rows in controls.items():
        for i, rec in enumerate(rows):
            D, f = rec["D"], rec["f"]
            h = indices[i] if part == "ideals" else [1] * len(f)
            actual = ambient(D, f, h)
            assert actual == list(map(int, rec["smith"])) == smith(D, f)
            seen += 1
    D = -20
    f = [1, 2, 3, 4, 5, 8, 9, 10]
    h = [2, 3] * 4
    actual = ambient(D, f, h)
    assert actual == ambient(D, f, [1] * len(f)) == smith(D, f)
    out = {
        "controls": seen,
        "D": D,
        "f": f,
        "h": h,
        "rank": len(actual),
        "smith": actual,
        "multiplicities": sorted(Counter(actual).items()),
        "discriminant": str(prod(actual)),
        "exponent": actual[-1],
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
