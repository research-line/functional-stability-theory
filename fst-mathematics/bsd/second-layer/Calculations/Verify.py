"""Verify the supplement, run ten calculations, and compare the transcript."""

from pathlib import Path
import subprocess as sp
import sys
import hashlib
import flint

if not __debug__:
    raise RuntimeError("Enable assertions")

root = Path(__file__).resolve().parent
expected = set(
    [
        "Bit.py",
        "Calibrate.py",
        "Compare.py",
        "Dyadic.py",
        "Exact.py",
        "First.json",
        "LIESMICH.md",
        "Local.py",
        "Manin2724.txt",
        "Measure.cpp",
        "Moment.cpp",
        "Moment.py",
        "Output.txt",
        "README.md",
        "Second.cpp",
        "Symbols.py",
        "Totals.py",
        "Units.py",
        "Vector.json",
        "Verify.py",
    ]
)
seen = set()
for line in (root / "SHA256SUMS").read_text(encoding="ascii").splitlines():
    digest, name = line.split("  ", 1)
    assert name in expected and name not in seen
    src = root / name
    assert not src.is_symlink() and src.is_file()
    assert hashlib.sha256(src.read_bytes()).hexdigest() == digest, name
    seen.add(name)
assert seen == expected
scripts = [
    "Units",
    "Exact",
    "Bit",
    "Dyadic",
    "Symbols",
    "Calibrate",
    "Local",
    "Totals",
    "Moment",
    "Compare",
]
lines = []


def show(data):
    lines.append(data)
    print(data, end="", flush=True)


show(f"Python {sys.version.split()[0]} python-flint {flint.__version__}\n")
for script in scripts:
    show(f"--- {script}\n")
    output = sp.check_output(
        [sys.executable, "-B", str(root / (script + ".py"))],
        cwd=root,
        text=True,
        encoding="utf-8",
    )
    show(output)
show("All ten checks passed.\n")
if "".join(lines) == (root / "Output.txt").read_text(encoding="utf-8"):
    print("Output matches the reference.")
else:
    print(
        "Output differs from the reference. Compare the transcript, including versions and ball endpoints.",
        file=sys.stderr,
    )
    sys.exit(2)
