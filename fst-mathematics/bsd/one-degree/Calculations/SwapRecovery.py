"""Reconstruct the principal block from one degree. Python 3, no dependencies.

The function recover takes the *labelled* unit data on a common list of
auxiliary probes. X, the list, is either exhaustive up to the theorem's
cutoff or accompanied by a cover of exterior unit pairs. This script
does not certify those arithmetic premises, nor prove minimality of I.
For a completely general finite list there is no such guarantee.
"""
from functools import lru_cache
from itertools import combinations
from math import isqrt
from random import Random
from Ratios import extract, units


def val(x, p, j):
    if x % (p**j) == 0:
        return j
    s = 0
    while x % p == 0:
        s += 1
        x //= p
    return s


def lengths(B, p, j):
    """Smith lengths of the kernel of an alternating matrix over Z/p^j."""
    n = len(B)
    if n < 2:
        return [j]*n
    s, i, l = min((val(B[a][b], p, j), a, b) for a,b in combinations(range(n), 2))
    if s == j:
        return [j]*n
    rem = [z for z in range(n) if z != i and z != l]
    Q = p**j
    inv = pow(B[i][l]//p**s, -1, Q)
    C = [[(B[a][b] - (B[i][a]*B[l][b]-B[i][b]*B[l][a])//p**s*inv) % Q
          for b in rem] for a in rem]
    return [s,s] + lengths(C, p, j)


def recover(p, j, I, X, data, *, exterior=None, exhaustive=False):
    """I and X have disjoint labels. data is indexed by frozensets of size n.
    exterior contains pairs of probes with a separate unit witness at n+2.
    If exhaustive, all needed unit positions below the certified cutoff
    must have been supplied. All local log bases must be consistent.
    """
    assert p >= 5 and all(p%d for d in range(2, isqrt(p)+1)) and j >= 1
    n, Q, base = len(I), p**j, frozenset(I)
    assert len(base.union(X)) == n+len(X) and data[base] % p
    assert all(len(k) == n and v % p for k,v in data.items())
    B = [[0]*n for _ in I]
    if n < 2:
        return B
    if not exhaustive and not exterior:
        raise ValueError('The scale needs an exhaustive cutoff or exterior unit witnesses')
    W = {frozenset(e) for e in exterior or []}
    pairs = list(combinations(I, 2))
    probes = list(combinations(X, 2))
    short = probes if exhaustive else [(x,y) for x,y in probes if frozenset([x,y]) in W]

    @lru_cache(None)
    def single(i, x):
        return data.get(base.difference([i]).union([x]), 0)

    @lru_cache(None)
    def pair(i, l, x, y):
        v = (single(i,x), single(l,y), single(i,y), single(l,x),
             data.get(base.difference([i,l]).union([x,y]), 0))
        if not all(v):
            return None
        den = pow(v[0]*v[1], -1, Q)
        A = (v[2]*v[3]*den) % Q
        F = (data[base]*v[4]*den) % Q
        t, _, e = extract(A, F, p, j)
        return t,e

    mins = {}
    for i, l in pairs:
        choices = [val(v[1], p, j) for x,y in short if (v := pair(i,l,x,y))]
        if not choices:
            raise ValueError('No scale witness for pair')
        mins[i,l] = min(choices)
    a,b = min(pairs, key=mins.get)
    s = mins[a,b]
    if s == j:
        return B
    refs = {i: next((x for x in X if single(a,x) and single(i,x)), None)
            for i in I if i != a}

    @lru_cache(None)
    def cross(i,x):
        if i == a or refs[i] == x:
            return 1
        h = refs[i]
        if h is None:
            raise ValueError('Missing reference')
        r = pair(a,i,x,h)
        if r:
            return r[0]
        for z in X:
            if z != h and z != x and pair(a,i,x,z) and pair(a,i,z,h):
                return pair(a,i,x,z)[0]*pair(a,i,z,h)[0] % Q
        raise ValueError('No unit comparison')

    def product(i,l,x,y):
        return pair(i,l,x,y)[1]*cross(i,x)*cross(l,y) % Q

    for i,l in pairs:
        found = set()
        for x,y in probes:
            if not (pair(i,l,x,y) and pair(a,b,x,y)):
                continue
            t = product(a,b,x,y)
            if val(t,p,j) != s:
                continue
            r = product(i,l,x,y)
            assert r % (p**s) == 0
            found.add(r * pow(t//(p**s), -1, Q) % Q)
        if len(found) != 1:
            raise ValueError('Missing or inconsistent sufficiently precise comparison')
        z = found.pop()
        assert val(z,p,j) == mins[i,l]
        B[I.index(i)][I.index(l)] = z
        B[I.index(l)][I.index(i)] = (-z)%Q
    return B


def check():
    rng = Random(12462724)
    calls = 0
    for p,j in [(5,2), (5,4), (7,3), (11,4)]:
        Q = p**j

        def unit():
            x = rng.randrange(1,Q)
            while x%p == 0:
                x = rng.randrange(1,Q)
            return x

        for n in range(2,8):
            I = list(range(n))
            pairs = list(combinations(I, 2))
            # The first column is all ones. The other columns separate
            # any two edges simultaneously by two nonzero colours.
            cuts = [set(), *({i} for i in I), *(set(e) for e in pairs)]
            X = list(range(n,n+len(cuts)))
            for s in (1,j-1,j):
                H = {(x,y): unit() if x == n else rng.randrange(Q)
                     for x,y in combinations(X,2)}
                M = {(i,x): 1+int(i in cuts[x-n]) for i in I for x in X}
                z = [unit() for _ in I+X]
                B = [[0]*n for _ in I]
                for i,l in pairs:
                    v = rng.randrange(s,j+1)
                    if i == 0 and l == 1:
                        v = s
                    B[i][l] = p**v*unit() % Q
                    B[l][i] = -B[i][l] % Q
                base = frozenset(I)
                common = unit()
                data = {base: common}
                for i in I:
                    for x in X:
                        v = M[i,x]**2*z[i]*z[x]*common % Q
                        data[base.difference([i]).union([x])] = v
                for i,l in pairs:
                    for x,y in combinations(X,2):
                        v = (B[i][l]*H[x,y]-M[i,x]*M[l,y]+M[i,y]*M[l,x])**2
                        v = (v*z[i]*z[l]*z[x]*z[y]*common) % Q
                        if v % p:
                            data[base.difference([i,l]).union([x,y])] = v
                # Complete synthetic data with known coverage, tested
                # both with and without explicitly marked exterior pairs.
                star = [(n,y) for y in X[1:]]
                R = recover(p,j,I,X,data,exterior=star)
                assert R == recover(p,j,I,X,data,exhaustive=True)
                t = 1 if s==j else pow(B[0][1]//p**s,-1,Q)
                assert R == [[a*t%Q for a in row] for row in B]
                assert lengths(R,p,j) == lengths(B,p,j)
                calls += 2
    print('synthetic reconstructions with guaranteed coverage', calls)
    # For 1246b1 the value eta=20 and B=0 mod 5 already force s=1.
    # This reproduces the six-unit calculation, not an exhaustive
    # search up to the theoretical arithmetic cutoff.
    P = [2251,2851,3851,18451]
    d = {frozenset(k):v for k,v in units(1246).items() if set(k)<=set(P)}
    assert len(d)==6
    m = lambda a,b: d[frozenset((P[a],P[b]))]
    inv = pow(m(0,3)*m(1,2),-1,25)
    A,F = m(0,2)*m(1,3)*inv % 25, m(0,1)*m(2,3)*inv % 25
    # In a minimal chart B is in 5R. A product B*H of valuation
    # one therefore certifies H a unit, since 5^2 is zero here.
    assert val(extract(A,F,5,2)[2],5,2)==1
    D = recover(5,2,P[:2],P[2:],d,exterior=[P[2:]])
    print('1246b1 normal form using inferred unit exterior', D)
    assert D==[[0,5],[20,0]] and lengths(D,5,2)==[1,1]
    try:
        recover(5,2,P[:2],P[2:],d)
    except ValueError:
        print('uncertified scale refused')
    else:
        raise AssertionError('unsafe scale')


if __name__ == "__main__":
    check()
