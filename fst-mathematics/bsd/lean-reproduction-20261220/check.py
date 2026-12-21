"""Check the released observations and optionally the pinned Lean sources."""

import argparse
import hashlib
import json
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
REV = "25d68c071b4859f800ddbe07a3d51f37830104d2"
FILES = ("README.md", "README_de.md", "results.json", "check.py")
SOURCE = ("ComparatorChallenges/BSD.lean", "ComparatorChallenges/BSD.json",
          "OAI/NumberTheory/BSD/WeakBSD.lean")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_results():
    manifest = (HERE / "SHA256SUMS").read_text("utf-8").splitlines()
    expected = [digest((HERE / f).read_bytes()) + "  " + f for f in FILES]
    require(manifest == expected, "file hashes or manifest entries differ")
    data = json.loads((HERE / "results.json").read_bytes())
    require(data["revision"] == REV and set(data["source_sha256"]) == set(SOURCE),
            "unexpected source selection")
    require(data["theorem"] == "WeierstrassCurve.Affine.Rat.weakBSD", "target")
    require(data["axioms_reported"] == ["propext", "Classical.choice", "Quot.sound"],
            "axioms")
    require(data["permitted_axioms"] == ["propext", "Classical.choice", "Quot.sound"],
            "permitted axioms")
    require(data["nanoda"] is False and data["definitions_to_fill"] == [], "options")
    result = data["comparator"]
    require(result["lean_default_kernel"] == result["result"] == "accepted", "verdict")
    control = data["controls"]
    require(control["positive"] == {"conclusion": "n = a", "outcome": "accepted"}
            and control["negative"] == {"conclusion": "n = n", "outcome": "rejected",
                                        "reason": "statement mismatch"}, "controls")
    require([p["task"] for p in data["phases"]] == [
        "controls", "project_import_scan", "solution_build", "comparator", "axiom_query"
    ], "phase list")
    for p in data["phases"]:
        start, end = [datetime.strptime(p[k], "%H:%M:%S") for k in ("start_utc", "end_utc")]
        require((end - start).total_seconds() == p["seconds"] > 0 and p["exit_code"] == 0,
                p["task"])
    print("PASS  Release hashes and internal checks. No Lean execution.")
    return data


def check_inputs(data, root):
    for name in SOURCE:
        content = (root / name).read_bytes()
        require(digest(content) == data["source_sha256"][name], name)
        if name.endswith(".json"):
            require(json.loads(content) == {
                "theorem_names": [data["theorem"]],
                "challenge_module": data["challenge"],
                "solution_module": data["solution"],
                "definition_names": data["definitions_to_fill"],
                "permitted_axioms": data["permitted_axioms"],
                "enable_nanoda": data["nanoda"],
            }, "challenge configuration")
        print("PASS ", name)


def scan(root, data):
    """Repeat the run's textual scan, not a Lean parser or dependency certificate."""
    root = root.resolve(strict=True)
    queue = [data["solution"]]
    hashes = {}
    total = 0
    while queue:
        module = queue.pop()
        if module in hashes:
            continue
        parts = module.split(".")
        require(all(p and "/" not in p and "\\" not in p and ":" not in p for p in parts),
                "module name")
        source = root.joinpath(*parts).with_suffix(".lean")
        if parts[0] in {"Mathlib", "Lean", "Std"}:
            require(not source.exists(), "shadowed dependency")
            continue
        require(source.is_file(), f"Missing module {module}. Check the checkout and external imports.")
        require(source.resolve(strict=True).is_relative_to(root) and not source.is_symlink(),
                "unexpected source path")
        raw = source.read_bytes()
        hashes[module] = digest(raw)
        total += len(raw)
        for line in raw.decode("utf-8-sig").splitlines():
            tokens = line.partition("--")[0].split()
            if "import" not in tokens:
                continue
            idx = tokens.index("import")
            if set(tokens[:idx]) - {"public", "private", "meta"}:
                continue
            tail = tokens[idx + 1:]
            if tail[:1] == ["all"]:
                tail = tail[1:]
            require(tail, "empty import")
            queue.append(tail[0])
    rows = "\n".join(f"{key} {hashes[key]}" for key in sorted(hashes))
    observed = {"modules": len(hashes), "bytes": total, "sha256": digest(rows.encode("utf-8"))}
    require(observed == data["project_import_scan"], "project import scan")
    print("PASS  Project import scan", observed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--inputs", type=Path, help="check the three files under a local source directory")
    mode.add_argument("--lean-dir", type=Path, help="scan a local pinned lean/ directory")
    args = parser.parse_args()
    try:
        results = read_results()
        if args.inputs or args.lean_dir:
            check_inputs(results, args.inputs or args.lean_dir)
        if args.lean_dir:
            scan(args.lean_dir, results)
    except (OSError, KeyError, TypeError, ValueError) as error:
        parser.exit(1, f"FAIL  {error}\n")
