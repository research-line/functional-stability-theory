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
    for name in ("LineCheck", "Local", "Ratios", "SwapRecovery", "OneTest"):
        match(name+".txt", cmd([sys.executable, "-B", name+".py"]))


def cpp(d):
    compiler = os.environ.get("CXX", "c++")
    exe = d/("pairs.exe" if os.name == "nt" else "pairs")
    cmd([compiler, "-std=c++17", "-O3", "PairTotals.cpp", "-o", str(exe)])
    from Local import PRIMES
    from LineCheck import MODELS, trace
    for N in MODELS:
        args = [str(exe), f"Manin{N}.txt", "2"]
        for q in PRIMES[N]:
            args.extend((str(q), str(trace(MODELS[N], q))))
        match(f"Pairs{N}.txt", cmd(args))


def lean(d):
    shutil.copyfile(root/"OneDegree.lean", d/"OneDegree.lean")
    version = cmd(["lean", "--version"], d)
    assert "version 4.36.0" in version
    msg = cmd(["lean", "-o", "OneDegree.olean", "OneDegree.lean"], d)
    assert msg.count('propext') == 2 and "sorryAx" not in msg
    cmd(["leanchecker", "OneDegree"], d,
        env={**os.environ, "LEAN_PATH":str(d)})
    print("verified OneDegree.lean with Lean 4.36.0 and leanchecker", flush=True)


def sage(d):
    for name in ("Reduction", "Regenerate", "FirstPrimes"):
        f = name+".py"
        shutil.copyfile(root/f, d/f)
        out = cmd([os.environ.get("SAGE_PYTHON", sys.executable), "-B", f], d)
        match(name+".txt", out)
    for n in ("1246", "2724"):
        f = "Manin"+n+".txt"
        assert (d/f).read_bytes() == (root/f).read_bytes()
        print("verified", f, flush=True)


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv)>1 else "core"
    choices = {"all","check","core","python","cpp","lean","sage"}
    if part not in choices:
        raise SystemExit("choose one of "+", ".join(sorted(choices)))
    check()
    if part in ("python","core","all"):
        python()
    if part not in ("check","python"):
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            if part in ("cpp","core","all"):
                cpp(folder)
            if part in ("lean","all"):
                lean(folder)
            if part in ("sage","all"):
                sage(folder)
