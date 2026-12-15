"""Replay each calculation and compare the complete JSON value with the reference file."""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = {
    "basic": ("PathNorms", "ConductorTests", "Smithfaktoren"),
    "ambient": ("AmbientLattices",),
    "sage": ("PairProducts", "IdealPairs"),
}


def integrity():
    rows = (HERE / "SHA256.tsv").read_text(encoding="utf-8").splitlines()
    checked = set()
    for row in rows[1:]:
        digest, n, name = row.split("\t")
        path = HERE / name
        if name in checked or path.resolve().parent != HERE or name != path.name:
            raise ValueError(f"Unexpected manifest entry {name!r}")
        data = path.read_bytes()
        if len(data) != int(n) or hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Modified file {name}")
        checked.add(name)
    required = {f"{nm}.{ext}" for names in SCRIPTS.values() for nm in names for ext in ("py", "json")}
    required.update({"control.json", "ideal_indices.json", "Replay.py", "README.md"})
    if required != checked:
        raise ValueError(f"Check file list {sorted(required ^ checked)}")
    print(f"SHA256 OK ({len(checked)} files)", flush=True)


def run(group):
    for stem in SCRIPTS[group]:
        data = json.loads((HERE / f"{stem}.json").read_bytes())
        raw = subprocess.check_output([sys.executable, "-B", f"{stem}.py"], cwd=HERE)
        # One script prints a summary before its last line. The Sage output can span lines.
        result = json.loads(raw.splitlines()[-1] if stem == "Smithfaktoren" else raw)
        if result != data:
            raise ValueError(f"Results differ for {stem}")
        print(f"{stem} OK", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=("check", *SCRIPTS))
    options = parser.parse_args()
    integrity()
    if options.group != "check":
        if not __debug__:
            raise RuntimeError("Enable assertions before running the calculations")
        run(options.group)


if __name__ == "__main__":
    main()
