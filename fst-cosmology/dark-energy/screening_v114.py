"""Reproduce the conditional screening thresholds in FST-DE 1.14.

Run with Python 3.10+ and the standard library. The fractions are exact for
the displayed inputs, not estimates of experimental precision. This is
arithmetic in two specified thin-shell prescriptions, not a local field
solution or a likelihood. Delta f_R = |f_R(env)-f_R(in)|, f_R(in) set to 0.
"""
import json
from decimal import Decimal, localcontext
from fractions import Fraction

SOLAR_POTENTIAL = Fraction("2.12e-6")
LIMIT = Fraction("2.3e-5")
TARGETS = ("1e-4", "1.2e-5", "1e-5", "1e-6", "1e-7", "9.8e-11")
SHELL_TOLERANCES = {"A": LIMIT, "B": LIMIT / 2}


def passes(target, index, eps_max, curvature_ratio):
    """Use a strict inequality before rounding, also at the boundary."""
    if index not in (1, 2) or min(target, eps_max, curvature_ratio) <= 0:
        raise ValueError("Positive inputs and index 1 or 2 are required")
    return target < (2 * SOLAR_POTENTIAL * eps_max) * curvature_ratio ** (index + 1)


def bracket(target, index, eps_max, places=18):
    """Enclose the critical curvature ratio to one decimal unit by integer bisection."""
    scale = 10 ** places
    lo, hi = 0, scale
    while not passes(target, index, eps_max, Fraction(hi, scale)):
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if passes(target, index, eps_max, Fraction(mid, scale)):
            hi = mid
        else:
            lo = mid
    return Fraction(lo, scale), Fraction(hi, scale)


def fmt(x, digits):
    with localcontext() as ctx:
        ctx.prec = max(60, digits + 16)
        return format(Decimal(x.numerator) / Decimal(x.denominator), f".{digits}f")


def report():
    rows = []
    for value in TARGETS:
        target = Fraction(value)
        row = {"target": value}
        for label, eps_max in SHELL_TOLERANCES.items():
            for n in (1, 2):
                lo, hi = bracket(target, n, eps_max)
                digits = 4 if target < Fraction("1e-10") else 2
                if fmt(lo, digits) != fmt(hi, digits):
                    raise ArithmeticError("Increase bracket precision before rounding")
                row[label + str(n)] = {
                    "lo": fmt(lo, 18),
                    "hi": fmt(hi, 18),
                    "displayed": fmt(lo, digits),
                    "passes_at_one": passes(target, n, eps_max, Fraction(1)),
                }
        rows.append(row)
    return {
        "convention": "A surface estimate; B long-range first-order estimate",
        "solar_potential": "2.12e-6",
        "gamma_benchmark": "2.3e-5",
        "max_field_difference_strict": {
            method: fmt(2 * SOLAR_POTENTIAL * eps, 14) for method, eps in SHELL_TOLERANCES.items()
        },
        "rows": rows,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
