"""Run from the directory of this file, under Python with python-flint."""

from pathlib import Path
import subprocess as sp
import hashlib
import sys
import json
import flint

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parent
seen = set()
for line in (root / "SHA256SUMS").read_text(encoding="ascii").splitlines():
    digest, name = line.split("  ", 1)
    assert (
        name
        and Path(name).name == name
        and "/" not in name
        and "\\" not in name
        and name not in seen
    )
    assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest, name
    seen.add(name)
assert seen == {
    "Curve.py",
    "Symbols.py",
    "Calibrate.py",
    "Units.py",
    "Index.py",
    "Dyadic.py",
    "Ternary.py",
    "NormLocal.py",
    "Verify.py",
    "Pair.json",
    "Candidates.json",
    "Manin2724.txt",
    "Output.txt",
    "README.md",
    "LIESMICH.md",
}
records = json.loads((root / "Candidates.json").read_text())
assert [r["p"] for r in records] == [5, 7, 11]
print("Python", sys.version.split()[0], "python-flint", flint.__version__, flush=True)
for script in ("Curve", "Symbols", "Calibrate", "Units", "Index", "Dyadic", "NormLocal"):
    print("---", script, flush=True)
    sp.run([sys.executable, "-B", str(root / (script + ".py"))], check=True, cwd=root)
print("All seven checks passed.")
