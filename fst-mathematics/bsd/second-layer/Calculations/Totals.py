"""Two compiled summation algorithms, followed by exact polynomial checks."""

import hashlib
import os
from pathlib import Path
import shutil
import subprocess as sp
import tempfile
from flint import fmpz_poly

if not __debug__:
    raise RuntimeError("Enable assertions")

root = Path(__file__).resolve().parent
src = root / "Manin2724.txt"
assert (
    hashlib.sha256(src.read_bytes()).hexdigest()
    == "510ecd2a7990bca0c7a9444c4c76174822c873b8692e2763e54e62df0bb820a5"
)
q = 2318249


def compute(name, *args):
    cc = os.getenv("CXX") or shutil.which("/usr/bin/clang++") or "c++"
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp) / name)
        sp.run(
            [
                cc,
                "-O3",
                "-std=c++17",
                "-pthread",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(root / (name + ".cpp")),
                "-o",
                exe,
            ],
            check=True,
        )
        return sp.check_output([exe, *args], cwd=root, text=True)


def rows(j):
    out = compute("Measure", str(j))
    assert f"coset {j} inputs 115912400" in out
    sums = [
        [int(x) for x in l.split()[1:]]
        for l in out.splitlines()
        if l.startswith(("base ", "teich "))
    ]
    near = [list(map(int, l.split())) for l in compute("Second", str(j)).splitlines()]
    assert sums == near
    assert len(sums) == 2 and all(len(r) == 25 for r in sums)
    return sums


B, T = rows(0)
C, U1 = rows(1)
assert B == C
print("U", *B)
print("T0", *T)
print("T1", *U1)


def reduce(A, P):
    a = [x % q for x in A]
    while a and not a[-1]:
        a.pop()
    while len(a) >= len(P):
        c = a[-1] * pow(P[-1], -1, q) % q
        for i, v in enumerate(reversed(P), 1):
            a[-i] = (a[-i] - c * v) % q
        while a and not a[-1]:
            a.pop()
    return a


def monic(A):
    return [x * pow(A[-1], -1, q) % q for x in A]


def gcdp(A, B):
    A = reduce(A, [0] * 80 + [1])
    B = reduce(B, [0] * 80 + [1])
    while B:
        A, B = B, reduce(A, B)
    return monic(A)


phi = [int(i % 5 == 0) for i in range(21)]
G = gcdp(B, phi)
print("Phi25 gcd", G)
assert G == [1, 496407, 1]
assert pow((G[1] ** 2 - 4) % q, (q - 1) // 2, q) == q - 1
assert reduce(T, G) == [19935, 1191154] and gcdp(phi, T) == [1]
print("T0 remainder", reduce(T, G), "gcd", gcdp(phi, T))
assert reduce(U1, G) == [1067444, 170306]
difference = [a - b for a, b in zip(U1, T)]
assert reduce(difference, G) == [1047509, 1297401] and gcdp(G, difference) == [1]
print("T1 remainder", reduce(U1, G), "difference", reduce(difference, G))
norm = int(fmpz_poly(phi).resultant(fmpz_poly(B)))
assert norm == (5 * q) ** 2
print("M2", norm, "full", 25 * norm)
