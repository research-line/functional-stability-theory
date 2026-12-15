"""Optional provenance check using SageMath 10.8 and three external data files.
Usage: sage -python -B Selection.py DIRECTORY
Obtain the three unmodified text files listed below from
https://www.dpmms.cam.ac.uk/~taf1000/g1data/
The files are inputs to the search, not to the arithmetic deductions.
"""
import ast
import hashlib
from pathlib import Path
import sys
from sage.all import EllipticCurve, GF, prime_range
from sage.databases.cremona import CremonaDatabase

FILES = {
    "sha5eqns.00000-49999": "cbc9641a2078b5c9350a760e0fe15157c31cd68273729474607937216bffac6f",
    "sha5eqns.50000-99999": "419d51040f78a773124bd8daef2f7ca59ff890985c848f836e26c77fb77f7093",
    "sha5eqns.100000-149999": "cd3d490493ce9da914783cb2669d80d513389e893f401f69dfbb44f89eea850b"
}


def fisher(folder):
    for filename, digest in FILES.items():
        raw = (folder/filename).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == digest, filename
        for line in raw.decode().splitlines():
            f = line.split()
            if (len(f)==7 and f[0].isdigit() and f[1].isalpha() and
                    f[3].startswith('[') and f[4]=='0' and int(f[-1])%25==0):
                yield ''.join(f[:3]), int(f[0]), ast.literal_eval(f[3])


def rank_two():
    db = CremonaDatabase()
    for N in range(11,10000):
        if N%5:
            for label, record in db.allcurves(N).items():
                if record[1]==2 and str(label).endswith('1'):
                    yield str(N)+label, N, list(map(int,record[0]))


def select(rows):
    primes = list(prime_range(2,5000))
    small = [q for q in primes if q<100 and q!=5]
    trials = [q for q in primes if q%25==1]
    total, valid = 0, 0
    kept = []
    for label, N, model in rows:
        total += 1
        if not N%5:
            continue
        E = EllipticCurve(model)
        if E.ap(5)%5 in (0,1):
            continue
        if not any(N%q and (E.ap(q)**2-4*q)%5 in (2,3) for q in small):
            continue
        if E.tamagawa_product()%5==0:
            continue
        valid += 1
        subset = []
        for q in trials:
            if N%q and E.ap(q)%25==2:
                C = E.change_ring(GF(q)).abelian_group()
                if sum(t%5==0 for t in C.invariants())==1:
                    subset.append(int(q))
            if len(subset)==4:
                break
        if len(subset)==4:
            cost = sum(q*r for i,q in enumerate(subset) for r in subset[:i])
            kept.append((N,cost,label,model,subset))
    return (total,valid,len(kept)), kept


if __name__ == '__main__':
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit('Run with assertions enabled and a directory argument')
    for origin, rows, key, required, expected in [
        ("Fisher",fisher(Path(sys.argv[1])),0,(2427,888,46),"1246b1"),
        ("Cremona",rank_two(),1,(1530,992,44),"2724a1")
    ]:
        counts, results = select(rows)
        print(origin, "rows, early filters, at least four", counts, flush=True)
        assert counts == required
        result = next(r for r in results if r[2]==expected)
        assert result[key] == min(r[key] for r in results)
        print("chosen", result, flush=True)
