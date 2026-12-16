"""Finite coefficients for the local norm test on the first degree-p layer."""

from math import comb
from fractions import Fraction


def run(p, c):
    # descending coefficients of the polynomial of theta
    g = [
        sum(v * comb(p - j, p - i) * (-1) ** (i - j) for j, v in enumerate(c[: i + 1]))
        for i in range(p + 1)
    ]
    # g(X) = f(X-1) is the polynomial of 1+theta
    assert g[0] == 1 and all(v % p == 0 for v in g[1:]) and g[-1] % (p * p)
    t = [p]
    for j in range(1, p + 1):
        t.append(-sum(g[k] * t[j - k] for k in range(1, j)) - j * g[j])
    assert t[1] == p and t[-1] % (p * p) == 0
    jmax = (p - 1) // 2
    # F=1+u+149u^2/F-753u^3/F^2 with u=t^2, F=x t^2
    a = [1]
    b = [1]
    for i in range(1, jmax + 1):
        a.append(
            int(i == 1)
            + (149 * b[i - 2] if i >= 2 else 0)
            - (753 * sum(b[j] * b[i - 3 - j] for j in range(i - 2)) if i >= 3 else 0)
        )
        b.append(-sum(a[j] * b[i - j] for j in range(1, i + 1)))
    omega = [1] + [-sum(j * a[j] * b[k - j] for j in range(1, k + 1)) for k in range(1, jmax + 1)]
    tr = sum(Fraction(w * t[2 * j + 1], 2 * j + 1) for j, w in enumerate(omega))
    residue = tr.numerator * pow(tr.denominator, -1, p * p) % (p * p)
    assert residue % p == 0 and residue
    print(p, "g", g, "traces", t[1:], "log-derivative", omega, "trace/p", residue // p)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    from pathlib import Path
    import json

    a = json.loads(Path(__file__).with_name("Candidates.json").read_text())
    assert [r["p"] for r in a] == [5, 7, 11]
    for r in a:
        run(r["p"], r["f"][::-1])
