"""Verify the archive and rerun the five exact checks. No network access."""

import hashlib
import subprocess
import sys
from pathlib import Path


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    root = Path(__file__).resolve().parent
    manifest = (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    scripts = ["Gram", "Quaternions", "Layers", "Corners", "Axes"]
    required = {name + ext for name in scripts for ext in (".py", ".txt")}
    required.update({"Verify.py", "README.md", "LIESMICH.md"})
    entries = {}
    for line in manifest:
        digest, name = line.split("  ", 1)
        if name not in required or name in entries:
            raise ValueError(f"Unexpected manifest entry: {name}")
        actual = hashlib.sha256((root / name).read_bytes()).hexdigest()
        if actual != digest:
            raise ValueError(f"SHA256 mismatch: {name}")
        entries[name] = digest
    if set(entries) != required:
        raise ValueError("Incomplete manifest")
    print(f"SHA256 OK for {len(required)} files")
    for name in scripts:
        result = subprocess.run(
            [sys.executable, "-B", name + ".py"],
            cwd=root,
            stdout=subprocess.PIPE,
            check=True,
        )
        expected = (root / (name + ".txt")).read_bytes()
        if result.stdout.replace(b"\r\n", b"\n") != expected:
            raise ValueError(f"Different output: {name}")
        print(f"{name}: exact output matches")


if __name__ == "__main__":
    main()
