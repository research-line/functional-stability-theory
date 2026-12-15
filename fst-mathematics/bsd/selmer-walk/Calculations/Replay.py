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
    for name in ("LineCheck", "Local46", "Types", "Waiting"):
        match(name+".txt", cmd([sys.executable, "-B", name+".py"]))


def census(d, args, suffix):
    file = d/("primes-"+suffix+".tsv")
    with file.open("xb") as writer:
        sp.run(args, cwd=root, stdout=writer, check=True)
    match("PrimeStats.txt", cmd([sys.executable, "-B", "PrimeStats.py", str(file)]))
    return file.read_bytes().replace(b"\r\n", b"\n")


def cpp(d):
    compiler = os.environ.get("CXX", "c++")
    def build(src):
        exe = d/(src+(".exe" if os.name == "nt" else ""))
        cmd([compiler, "-std=c++17", "-O3", src+".cpp", "-o", str(exe)])
        return str(exe)
    rows = census(d, [build("Census")], "cplusplus")
    args = [build("ThreePairs"), "Manin2724.txt", "2", "251", "2", "192251", "627", "1212251", "1377", "1449001", "-1498"]
    out = cmd(args)
    match("ThreePairs.txt",out)
    records = {q:(m,k,u,v) for q,m,k,u,v in
               (tuple(map(int,x.split())) for x in rows.splitlines())}
    for r,a in zip(args[3::2],args[4::2]):
        m,k,u,v = records[int(r)]
        assert int(r)+1-m == int(a) and k>=3
    for line in out.splitlines()[2:]:
        q,r,value,zero,s = map(int,line.split())
        assert zero==0 and s%125 == 2*value%125
        _,_,u,v = records[q]
        _,_,a,b = records[r]
        det = u*b-v*a
        from PrimeStats import val
        assert min(3,2*val(det,3)) == val(value,3)
    print("verified independent coordinate predictions",flush=True)
    return rows


def lean(d):
    name="WalkStep"
    shutil.copyfile(root/(name+".lean"), d/(name+".lean"))
    version = cmd(["lean", "--version"], d)
    assert "version 4.36.0" in version
    msg = cmd(["lean", "-o", name+".olean", name+".lean"], d)
    report = (root/"WalkStep.txt").read_text(encoding="utf-8").splitlines()
    assert msg.strip().splitlines() == report[1:4]
    assert "sorryAx" not in msg and len(report)==5
    cmd(["leanchecker", name], d, env={**os.environ,"LEAN_PATH":str(d)})
    print("verified WalkStep.lean with Lean 4.36.0 and leanchecker",flush=True)


def sage(d):
    py = os.environ.get("SAGE_PYTHON",sys.executable)
    shutil.copyfile(root/"Regenerate.py",d/"Regenerate.py")
    match("Regenerate.txt",cmd([py,"-B","Regenerate.py"],d))
    assert (d/"Manin2724.txt").read_bytes()==(root/"Manin2724.txt").read_bytes()
    print("verified Manin2724.txt with both symbol engines",flush=True)
    return census(d,[py,"-B","CensusPARI.py"],"sage")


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
            folder=Path(name)
            if part in ("cpp","core","all"):
                left=cpp(folder)
            if part in ("lean","all"):
                lean(folder)
            if part in ("sage","all"):
                right=sage(folder)
            if part=="all":
                assert left==right
                print("identical census files",len(left),"bytes",flush=True)
