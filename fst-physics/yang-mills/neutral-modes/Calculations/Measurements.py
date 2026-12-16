"""Fourier probabilities and the zero-sum subspace. Exact rational arithmetic."""

from fractions import Fraction as Q
from itertools import product


def cos(k, b):
    # Twice the cosine of 2 pi k/b.
    return Q(
        {2: (2, -2), 3: (2, -1, -1), 4: (2, 0, -2, 0), 6: (2, 1, -1, -2, -1, 1)}[b][
            k % b
        ],
        2,
    )


def test(b):
    roots = examples = forms = 0
    for tau in (Q(1, 2), Q(1, 512), Q(1, 2**40)):
        for t in (Q(0), Q(1, 3), Q(5, 7), Q(1)):
            for a in range(b):
                # w=t*exp(2*pi*i*a/b).
                correction = (
                    1 - (1 - tau) * sum(t ** (2 * j) for j in range(b)) / b
                ) / b
                p = [
                    correction
                    + (1 - tau)
                    * sum(
                        t ** (j + k) * cos((j - k) * (a - c), b)
                        for j, k in product(range(b), repeat=2)
                    )
                    / b**2
                    for c in range(b)
                ]
                assert sum(p) == 1 and min(p) >= tau / b
                if t == 1:
                    assert p[a] == 1 - tau + tau / b and min(p) == tau / b
                    roots += 1
                for vec in product((-1, 0, 1), repeat=b):
                    if sum(vec) != 0 or not any(vec):
                        continue
                    moment = sum(x * w for x, w in zip(vec, p))
                    var = sum(x * x * w for x, w in zip(vec, p)) - moment**2
                    assert var >= (tau / b) * sum(x * x for x in vec)
                    forms += 1
                examples += 1
    print("order", b, "laws", examples, "root checks", roots, "forms", forms)


for b in (2, 3, 4, 6):
    test(b)
