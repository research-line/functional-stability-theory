"""Recover the two ratios from labelled unit values, then check every usable quartet."""
import sys
from itertools import combinations
from pathlib import Path
from collections import Counter
from LineCheck import trace, MODELS
from Local import PRIMES
if not __debug__:
    sys.exit("Enable assertions")


def lift(x, sign, p, j):
    # sign is the required residue mod p, not an ordered sign.
    v = sign % p
    assert v and (v*v-x) % p == 0
    q = p
    for _ in range(1, j):
        assert (v*v-x) % q == 0
        v += q * (((x-v*v)//q) * pow(2*v, -1, p) % p)
        q *= p
    assert v*v % q == x % q
    return v


def extract(A, F, p, j):
    Q = p**j
    assert A % p and F % p
    tau = lift(A, (1+A-F)*pow(2, -1, p), p, j)
    rho = lift(F, 1-tau, p, j)
    eta = (1-tau-rho) % Q
    assert eta % p == 0
    return tau, rho, eta


def units(N):
    qs = PRIMES[N]
    f = Path(f"Pairs{N}.txt").read_text().splitlines()
    a = f[0].split()
    assert a[:2] == ['N', str(N)] and a[6:] == ['mode', '2']
    scale = int(a[3])
    gs = dict(tuple(map(int, t.split(':'))) for t in f[1].split())
    assert list(gs) == qs
    for q in qs:
        assert all(len({pow(g, j, q) for j in range(q-1)}) < q-1 for g in range(2, gs[q]))
        assert len({pow(gs[q], j, q) for j in range(q-1)}) == q-1
    ds = {}
    counts = 0
    h = {q: trace(MODELS[N], q)-2 for q in qs}
    for l in f[2:]:
        q, r, value, total, raw = map(int, l.split())
        assert (q, r) not in ds and q < r
        assert value == raw*pow(scale, -1, 25) % 25
        assert total == h[q]*h[r]*int(a[5])
        ds[q, r] = value
        counts += (q-1)*(r-1)
    assert set(ds) == set(combinations(qs, 2))
    print('level', N, 'sums', len(ds), 'units', sum(v%5 != 0 for v in ds.values()),
          'arguments', counts, 'integer margins', 50*len(ds))
    return {k: v for k, v in ds.items() if v%5}


def analyze(N):
    d = units(N)
    stats = Counter()
    for i, l, x, y in combinations(PRIMES[N], 4):
        pairs = [(i,l), (x,y), (i,x), (l,y), (i,y), (l,x)]
        if not all(k in d for k in pairs):
            continue
        v = tuple(d[k] for k in pairs)
        den = pow(v[4]*v[5], -1, 25)
        A = (v[2]*v[3]*den) % 25
        F = (v[0]*v[1]*den) % 25
        tau, rho, eta = extract(A, F, 5, 2)
        print((i,l,x,y), v, 'A,F,tau,rho,eta', (A,F,tau,rho,eta))
        stats[eta] += 1
    print('eta counts', sorted(stats.items()))
    if N == 1246:
        assert stats == {0:3, 5:1, 10:1, 15:2, 20:2}
    else:
        assert stats == {0:4}


def full():
    ctr = 0
    for p, j in [(5, 1), (5, 2), (5, 3), (5, 4), (7, 2), (7, 3), (11, 2), (13, 2)]:
        Q = p**j
        pairs = set()
        for t in range(Q):
            if t % p in (0, 1):
                continue
            for e in range(0, Q, p):
                A, F = t*t % Q, (1-t-e)**2 % Q
                assert (A,F) not in pairs
                pairs.add((A,F))
                tt, _, ee = extract(A,F,p,j)
                assert t == tt and e == ee
        assert len(pairs) == (p-2)*p**(2*j-2)
        ctr += len(pairs)
    print('signed-lift tests', ctr)
    # A valuation list does not retain cancellation in an alternating matrix.
    def pf(v):
        a,b,c,d,e,f = v
        return a*f-b*e+c*d
    assert pf((1,1,1,1,1,1)) == 1
    assert pf((1,1,1,1,2,1)) == 0
    # Uniform pair bound with inclusion-exclusion errors.
    from fractions import Fraction as R
    e = R(1, 4096)
    prob = ((R(4,5)**5 - 32*e) * (R(4,5)**6*R(3,4)**2 - 256*e))/(1+e)**2
    assert prob > R(1,40)
    print('lower bound', prob, '>', R(1,40))


if __name__ == "__main__":
    for N in MODELS:
        analyze(N)
    full()
