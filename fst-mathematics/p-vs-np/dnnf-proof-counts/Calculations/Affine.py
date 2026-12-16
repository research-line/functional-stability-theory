"""Exhaustive small checks for the affine perturbation and bent extension."""

from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def parity(x):
    return x.bit_count() & 1


def box(signs, increments, base):
    if not increments:
        return signs[base]
    h, *rest = increments
    return box(signs, rest, base) * box(signs, rest, base ^ h)


def main():
    directions = []
    for order in (2, 3):
        for hs in product(range(1, 8), repeat=order):
            if sum(h.bit_count() for h in hs) == sum(hs).bit_count():
                directions.append(hs)
    # Check that the selected supports really are disjoint.
    assert all(
        not (a & b) for hs in directions for j, a in enumerate(hs) for b in hs[:j]
    )
    assert len(directions) == 18
    orthogonal = [[(-1) ** parity(w & z) for z in range(64)] for w in range(64)]
    sums = shifts = differences = 0
    for table in range(256):
        g = [(-1) ** ((table >> x) & 1) for x in range(8)]
        full = [g[z % 8] * (-1) ** parity((z % 8) & (z >> 3)) for z in range(64)]
        for w, row in enumerate(orthogonal):
            assert sum(a * b for a, b in zip(row, full)) == 8 * g[w >> 3] * (
                -1
            ) ** parity((w % 8) & (w >> 3))
            sums += 1
        for delta in range(1, 64):
            assert sum(full[z] != full[z ^ delta] for z in range(64)) == 32
            shifts += 1
        references = [box(g, hs, x) for hs in directions for x in range(8)]
        for a, b in product(range(8), range(2)):
            altered = [g[x] * (-1) ** (b + parity(a & x)) for x in range(8)]
            assert references == [
                box(altered, hs, x) for hs in directions for x in range(8)
            ]
            differences += len(references)
    print(
        "Walsh coefficients",
        sums,
        "balanced derivatives",
        shifts,
        "mixed differences",
        differences,
    )


if __name__ == "__main__":
    main()
