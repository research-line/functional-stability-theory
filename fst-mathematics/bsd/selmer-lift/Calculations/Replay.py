"""Replay the numerical and algebraic checks from the released files."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tempfile

root = Path(__file__).resolve().parent
if not __debug__:
    sys.exit("Enable assertions")


def cmd(a, at=root, **kw):
    return sp.run(a, cwd=at, capture_output=True, check=True, text=True, **kw).stdout


def match(name, s):
    expected = (root/name).read_text(encoding="utf-8")
    norm = lambda x: [r.rstrip() for r in x.strip().splitlines()]
    if norm(expected) != norm(s):
        raise ValueError(f"{name} differs from the recorded output")
    print("verified", name, flush=True)


def check():
    manifest = (root/"SHA256.tsv").read_text().splitlines()
    assert manifest[0].split() == ["SHA256", "Bytes", "File"]
    done = set()
    for line in manifest[1:]:
        h, n, f = line.split("\t")
        assert f not in done and Path(f).name == f
        done.add(f)
        b = (root/f).read_bytes()
        assert len(b) == int(n) and hashlib.sha256(b).hexdigest() == h, f
    assert {x.name for x in root.iterdir() if x.is_file()} == done | {"SHA256.tsv"}
    print("manifest entries", len(done), flush=True)


def python():
    for name in ["Profiles","Exhaust","Pencils","LineCheck","Points","Independent"]:
        match(name+".txt", cmd([sys.executable, "-B", name+".py"]))


def lean(d):
    name="Lift"
    shutil.copyfile(root/(name+".lean"), d/(name+".lean"))
    version = cmd(["lean", "--version"], d)
    assert "version 4.36.0" in version
    msg = cmd(["lean", "-o", name+".olean", name+".lean"], d)
    report = (root/"Lift.txt").read_text(encoding="utf-8").splitlines()
    assert msg.strip().splitlines() == report[1:8]
    assert "sorryAx" not in msg and len(report)==9
    cmd(["leanchecker", name], d, env={**os.environ,"LEAN_PATH":str(d)})
    print("verified Lift.lean with Lean 4.36.0 and leanchecker",flush=True)


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv)>1 else "core"
    choices = {"all","check","core","python","lean","sage"}
    if part not in choices:
        raise SystemExit("choose one of "+", ".join(sorted(choices)))
    check()
    if part in ("python","core","all"):
        python()
    if part in ("lean","all"):
        with tempfile.TemporaryDirectory() as name:
            lean(Path(name))

    if part in ("sage","all"):
        py = os.environ.get("SAGE_PYTHON",sys.executable)
        # Discard Sage's size advisory, which can go to either stream.
        report = cmd([py, "-B", "Explore.py"])
        lines = [s for s in report.splitlines()
                 if s.strip() != "Warning: more than 10^7 terms to sum"]
        match("Explore.txt","\n".join(lines))
