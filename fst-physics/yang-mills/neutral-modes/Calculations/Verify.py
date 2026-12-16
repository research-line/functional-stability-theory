"""Verify the accompanying files, run the exact checks and compare the log."""

import hashlib
import subprocess as sp
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parent
scripts = ["Twist", "Cycle", "Detour", "Clipping", "Clusters", "Fock", "Measurements"]
seen = set()
for line in (root / "SHA256SUMS").read_text(encoding="ascii").splitlines():
    digest, name = line.split("  ", 1)
    assert name and Path(name).name == name and "/" not in name
    assert "\\" not in name and name not in seen
    assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest, name
    seen.add(name)
assert seen == {"Verify.py", "Output.txt", "README.md", "LIESMICH.md"} | {
    s + ".py" for s in scripts
}
log = []
for name in scripts:
    header = "--- " + name
    print(header, flush=True)
    result = sp.run(
        [sys.executable, "-B", str(root / (name + ".py"))],
        cwd=root,
        check=True,
        stdout=sp.PIPE,
        text=True,
    )
    print(result.stdout, end="", flush=True)
    log.append(header + "\n" + result.stdout)
assert "".join(log) == (root / "Output.txt").read_text(encoding="utf-8")
print("All seven checks passed. Output matches the reference.")
