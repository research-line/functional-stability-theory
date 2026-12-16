"""Structured defect configurations, including ones detected by the majority
argument even though the label at one designated corner changes."""

import math

from Layers import torus


def run(shape):
    P = math.prod(shape[:-1])
    points, check = torus(shape)
    T = shape[-1]
    count = good = 0
    for z in [1, 2]:
        for x in sorted({0, 1, P // 3, P - 1}):
            for t in (0, T // 2, T - 1):
                data = [0] * len(points)
                data[x * T + t] = z
                big, diff, cert = check(data)
                assert big == 0 and diff == int(t != T - 1)
                if t != T - 1:
                    assert diff and cert
                    good += 1
                count += 1
    for v in range(len(shape)):
        test = [int(p[v] >= shape[v] // 2) for p in points]
        big, diff, cert = check(test)
        assert big and not cert and diff == int(v == len(shape) - 1)
        count += 1
    for t0 in [0, T // 2, T - 1]:
        for d in [1, 2, 3, 4]:
            spins = [
                1
                if all((j + 1) % s < d for j, s in zip(v[:-1], shape[:-1]))
                and (v[-1] - t0) % T < d
                else 0
                for v in points
            ]
            check(spins)
            count += 1
    print(shape, "structured", count, "single mismatch with majority certificate", good)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for shape in [(68, 68), (12, 12, 12), (12, 16, 16)]:
        run(shape)
