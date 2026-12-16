"""First moment on the wild line. Temporary executable only."""
from pathlib import Path
import os
import shutil
import subprocess as sp
import tempfile

from flint import fmpz, nmod_poly

if not __debug__:
    raise RuntimeError("Enable assertions")

root = Path(__file__).resolve().parent
P = 29 * (1 << 57) + 1
q = 2318249
assert fmpz(P).is_prime() and fmpz(q).is_prime()


def ap(p):
    def term(a):
        if a % p == 0:
            return 0
        return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

    return -sum(term(x**3 - x*x - 149*x + 753) for x in range(p))


with tempfile.TemporaryDirectory() as td:
    exe = str(Path(td) / "Moment")
    cc = os.getenv("CXX") or shutil.which("/usr/bin/clang++") or "c++"
    sp.run(
        [
            cc, "-std=c++17", "-O3", "-pthread", "-Wall", "-Wextra", "-Werror",
            str(root / "Moment.cpp"), "-o", exe,
        ],
        check=True,
    )

    def run(p, a, chunk, threads):
        cmd = [exe, *map(str, [p, a, 0, 1374, chunk, threads])]
        data = sp.run(cmd, cwd=root, capture_output=True, text=True)
        if data.returncode:
            raise RuntimeError(data.stdout[-1000:] + data.stderr[-1000:])
        lines = data.stdout.splitlines()
        assert lines[0].startswith("orbits 1374 ")
        rows = [l.split() for l in lines if l.startswith("covered ")]
        assert all(r[1] == "0" and len(r) == 29 for r in rows)
        assert [int(r[2]) for r in rows] == list(range(chunk, 1374, chunk)) + [1374]
        assert lines[-1].startswith("output ")
        assert rows[-1][4:] == lines[-1].split()[1:]
        values = list(map(int, rows[-1][4:]))
        assert len(values) == 25 and all(0 <= v < p for v in values)
        if p <= 510:
            assert lines[-2].startswith("direct ")
            assert lines[-2].split()[1:] == rows[-1][4:]
            print("direct check", p, "passed")
        return values

    for p in (7, 13, 31, 251, 499):
        run(p, ap(p), 1374, 3)
    values = run(q, -1126, 138, 4)

print("linear", *values)
f = nmod_poly(values, q)
G = nmod_poly([1, 496407, 1], q)
assert len(G.factor()[1]) == 1 and G.factor()[1][0][1] == 1
r = f % G
s = (r * pow(1126, -2, q)) % G
print("H at G", int(r[0]), int(r[1]))
print("derivative at G", int(s[0]), int(s[1]))
assert r == nmod_poly([927091, 2304902], q)
assert s == nmod_poly([776041, 1313038], q)
assert f.gcd(G) == nmod_poly([1], q)
