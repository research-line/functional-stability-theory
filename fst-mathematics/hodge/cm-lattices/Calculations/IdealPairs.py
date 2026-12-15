"""Independent test of primitive and nonprincipal period ideals.
SageMath. Columns of multiplication on periods are transposed on H^1.
No splitting field and no local cyclic bases are used in the test.
"""

import json
from functools import lru_cache
from itertools import product
from math import comb

from sage.all import ZZ, gcd, identity_matrix, matrix


@lru_cache(None)
def action(D, f, h):
    t = D % 2
    n = (t * t - D) // 4
    # In O_f take the ideal (h,b+f*tau) of index h. h=1 is the principal test.
    b = next(i for i in range(h) if (i * i + t * f * i + f * f * n) % h == 0)
    if h > 1:
        assert ZZ(h).is_prime() and f % h != 0 and 4 * h < abs(D) * f * f
    A = matrix(ZZ, [[-b, -((b * b + t * f * b + f * f * n) // h)], [h, b + t * f]]).transpose()
    assert A.trace() == t * f and A.det() == f * f * n
    # The centralizer is Q[I,A], the integral coefficients follow by content one.
    assert gcd([A[1, 0], A[0, 1], A[1, 1] - A[0, 0]]) == 1
    return A


@lru_cache(None)
def pair(D, L, R):
    f, h = L
    g, k = R
    I = identity_matrix(ZZ, 2)
    U = (
        g * action(D, f, h).tensor_product(I)
        + f * I.tensor_product(action(D, g, k))
        - f * g * (D % 2) * identity_matrix(ZZ, 4)
    )
    ker = U.right_kernel_matrix()
    assert U.rank() == 2 and ker.nrows() == 2 and (ker * U.transpose()).is_zero()
    assert list(ker.elementary_divisors()) == [1, 1]
    return ker.rows()


def verify(D, f, h):
    m = len(f)
    r = comb(m, m // 2)
    info = list(zip(f, h))
    rows = []

    def visit(rest, state):
        if not rest:
            rows.append([state.get(i, 0) for i in range(1 << m)])
            return
        i = rest[0]
        for j in rest[1:]:
            for z in pair(D, info[i], info[j]):
                v = {
                    t + (a << i) + (b << j): w * z[2 * a + b]
                    for t, w in state.items()
                    for a, b in product([0, 1], repeat=2)
                    if z[2 * a + b]
                }
                visit([x for x in rest if x not in (i, j)], v)

    visit(list(range(m)), {0: ZZ(1)})
    H = matrix(ZZ, rows).hermite_form(include_zero_rows=False)
    assert H.nrows() == r and H.elementary_divisors() == [1] * r
    J = matrix(ZZ, r, 1 << m, lambda i, j: (-1) ** int(j).bit_count() * H[i, (1 << m) - 1 - j])
    G = J * H.transpose()
    assert G.is_symmetric()
    return [int(x) for x in G.elementary_divisors()]


out = []
profiles = [
    ([1, 1], [2, 1]),
    ([1, 3], [2, 2]),
    ([1, 1, 1, 1], [2, 2, 1, 1]),
    ([1, 3, 5, 7], [2, 1, 2, 2]),
    ([1, 1, 3, 3, 5, 9], [1, 2, 2, 1, 2, 2]),
    ([1, 3, 5, 7, 9, 11], [2, 2, 2, 2, 2, 2]),
]
for D in [-15, -20, -23]:
    extra = [([1, 2, 3, 4], [2, 3, 2, 3]), ([1, 2, 3, 4, 5, 8], [2, 3, 2, 3, 2, 3])] if D == -20 else []
    for f, h in profiles + extra:
        a = verify(D, f, h)
        b = verify(D, f, [1] * len(f))
        assert a == b
        out.append({"D": D, "f": f, "period_ideal_indices": h, "rank": len(a), "index": 1, "smith": a})
print(json.dumps({"tests": len(out), "all_equal": True, "profiles": out}, indent=2))
