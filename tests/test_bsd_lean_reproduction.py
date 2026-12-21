"""Offline release checks for the 20 December 2026 BSD comparison."""

import hashlib
import json
import runpy
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "fst-mathematics" / "bsd" / "lean-reproduction-20261220"
PIN = "25d68c071b4859f800ddbe07a3d51f37830104d2"


def test_release_bytes_and_scope():
    digest = hashlib.sha256((PACKAGE / "SHA256SUMS").read_bytes()).hexdigest()
    assert digest == "12bb81373f6cc1033e0cb79b67ef09c82fbb5bc7530ca722a888b9c0271ce650"
    checker = runpy.run_path(str(PACKAGE / "check.py"))
    data = checker["read_results"]()
    assert data["revision"] == PIN
    assert data["family"] == 386
    assert data["historical_run"]["solution_built_before_comparison"]
    assert data["historical_run"]["same_working_directory"]
    assert not data["historical_run"]["independent_second_kernel"]
    assert data["permitted_axioms"] == data["axioms_reported"]
    assert {row["task"]: row["seconds"] for row in data["phases"]} == {
        "controls": 5, "project_import_scan": 2, "solution_build": 10995,
        "comparator": 5731, "axiom_query": 135,
    }
    for name in ("README.md", "README_de.md"):
        assert PIN in (PACKAGE / name).read_text(encoding="utf-8")


def test_local_source_scan_rejects_changes(tmp_path):
    checker = runpy.run_path(str(PACKAGE / "check.py"))
    files = {"Example": b"import Std\npublic import Smaller\n", "Smaller": b"import Lean\n"}
    for module, data in files.items():
        (tmp_path / f"{module}.lean").write_bytes(data)
    lines = "\n".join(f"{key} {hashlib.sha256(files[key]).hexdigest()}" for key in sorted(files))
    reference = {
        "solution": "Example",
        "project_import_scan": {
            "modules": 2,
            "bytes": sum(map(len, files.values())),
            "sha256": hashlib.sha256(lines.encode()).hexdigest(),
        },
    }
    checker["scan"](tmp_path, reference)
    (tmp_path / "Smaller.lean").write_bytes(b"import Lean -- changed\n")
    with pytest.raises(ValueError, match="project import scan"):
        checker["scan"](tmp_path, reference)
    (tmp_path / "Smaller.lean").write_bytes(b"import Init\n")
    with pytest.raises(ValueError, match="Missing module Init"):
        checker["scan"](tmp_path, reference)


def test_pinned_input_hashes():
    data = json.loads((PACKAGE / "results.json").read_bytes())
    assert data["source_sha256"] == {
        "ComparatorChallenges/BSD.lean": "425a08acce69b71b7892d93baa139fe2692015faf332540e750c0bddeb7059fa",
        "ComparatorChallenges/BSD.json": "33ee4265f5cc16df1f120261e716c74be20fb401dcd6b4a581efe71f9085c674",
        "OAI/NumberTheory/BSD/WeakBSD.lean": "5811142e01e75762654579e9268875bf8c4f06e97064222ae2f2393696d1c52b",
    }
