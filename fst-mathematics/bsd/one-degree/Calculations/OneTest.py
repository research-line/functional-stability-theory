"""One exterior test. Construct sparse unit observations and verify them.
All examples in this file are synthetic. Labels are integers. In verify(),
data[frozenset(S)] is a unit of degree n. The additional premise is
that the exterior pair X[0], X[1] tested positive at degree n+2.
No values of the hidden matrix are passed to verify().
"""
from itertools import combinations
from functools import lru_cache
from random import Random
from Ratios import extract
from SwapRecovery import val


def verify(p, j, I, X, data, positive):
    """I is minimal. The provider chooses the first row as the common
    reference and, for a nonzero matrix, the first two rows as pivot.
    Return the normalized alternating block. Reject an unverified claim.
    """
    Q = p**j
    base = frozenset(I)
    n = len(I)
    assert n >= 2 and len(base.union(X)) == n+len(X)
    x, y = X[:2]
    assert positive == base.union([x, y])
    assert all(len(k) == n and 0 < v < Q and v % p for k,v in data.items())

    def inv(u):
        return pow(u, -1, Q)

    def obs(rows, cols):
        return data.get(base.difference(rows).union(cols), 0)

    def one(i,z):
        return obs([i], [z])

    for i in I:
        for z in X:
            assert one(i,z)
    a, b = I[:2]

    @lru_cache(None)
    def pair(i,l,u,v):
        h = obs([i,l], [u,v])
        if not h:
            return None
        r = inv(one(i,u)*one(l,v))
        A, F = one(i,v)*one(l,u)*r % Q, h*data[base]*r % Q
        t, _, e = extract(A,F,p,j)
        return t,e

    # Read each normalized cross row using the common column
    # and one reference with a different slope modulo p.
    m = {(a,z):1 for z in X}
    for i in I[1:]:
        h = next(w for w in X[1:] if pair(a,i,w,x))
        for z in X:
            if z == x:
                m[i,z] = 1
            elif (direct := pair(a,i,z,x)):
                m[i,z] = direct[0]
            else:
                m[i,z] = pair(a,i,z,h)[0]*pair(a,i,h,x)[0] % Q
    assert any(m[i,y] % p != 1 for i in I)

    def product(i,l,u,v):
        return pair(i,l,u,v)[1]*m[i,u]*m[l,v] % Q

    B = [[0]*n for _ in I]
    idx = {i:k for k,i in enumerate(I)}
    # The first two rows are separated in column y in this implementation.
    s = val(product(a,b,x,y),p,j)
    if s < j:
        for i,l in combinations(I,2):
            z = next(w for w in X[1:] if pair(i,l,x,w)
                     and pair(a,b,x,w) and val(product(a,b,x,w),p,j)==s)
            r, t = product(i,l,x,z), product(a,b,x,z)
            assert r % (p**s) == 0
            c = r*inv(t//(p**s)) % Q
            B[idx[i]][idx[l]] = c
            B[idx[l]][idx[i]] = -c % Q
        return B

    for i,l in combinations(I,2):
        if (m[i,y]-m[l,y]) % p:
            assert product(i,l,x,y)==0

    # Equal slopes require a triple check. The cross determinant
    # is expanded in the order (i,l,k) and (x,y,z).
    for i,l in combinations(I,2):
        if (m[i,y]-m[l,y]) % p:
            continue
        z = next(w for w in X[2:] if (m[i,w]-m[l,w]) % p)
        k = next(c for c in I if (m[c,y]-m[i,y]) % p)
        assert product(i,l,x,z)==0 and product(i,l,y,z)==0
        D = (m[l,y]*m[k,z]-m[k,y]*m[l,z] + m[i,y]*(m[l,z]-m[k,z])
             + m[i,z]*(m[k,y]-m[l,y])) % Q
        assert D % p
        triple = obs([i,l,k], [x,y,z])
        assert triple
        ratio = triple*data[base]**2*inv(one(i,x)*one(l,y)*one(k,z))
        if (ratio*(m[i,x]*m[l,y]*m[k,z])**2 - D**2) % Q:
            raise ValueError("triple mismatch")
    return B


def check(p,j,n,rng,case):
    Q = p**j
    def unit():
        r = 0
        while r % p == 0:
            r = rng.randrange(1,Q)
        return r
    L = 1
    while (p-1)**L < n:
        L += 1
    I = list(range(n))
    X = list(range(n,n+1+L))
    x,y = X[:2]
    a,b = I[:2]
    base = frozenset(I)
    # First two words are constant. The remaining words are distinct.
    repeated = sum((p-1)**k for k in range(L))
    codes = [0,repeated]
    codes += [u for u in range(n) if u not in codes][:n-2]
    B = [[0]*n for _ in I]
    s = min(case,j)
    if case < 0:
        s = j
    for i,l in combinations(I,2):
        c = p**s * (unit() if (i,l)==(a,b) else rng.randrange(Q)) % Q
        B[i][l] = c
        B[l][i] = -c % Q
    m = {(i,x):1 for i in I}
    for i in I:
        for k,z in enumerate(X[1:]):
            m[i,z] = (1 + (codes[i]//(p-1)**k)%(p-1)
                      + (0 if i==0 else p*rng.randrange(Q//p)))
    H = {(u,v):unit() if u==x else rng.randrange(Q) for u,v in combinations(X,2)}
    if case < 0:
        i,l = next((i,l) for i,l in combinations(I,2) if (m[i,y]-m[l,y])%p==0)
        B[i][l], B[l][i] = p, Q-p
        H = {(u,v):unit() if (u,v)==(x,y) else 0 for u,v in combinations(X,2)}
    # Diagonal rescalings are absorbed into the arbitrary unit weights.
    common = unit()
    wt = {u:unit() for u in I+X}
    data = {base:common}

    def entry(u,v):
        if u>v:
            return -entry(v,u)
        if v<n:
            return B[u][v]
        return m[u,v] if u<n else H[u,v]

    def pf(z):
        if not z:
            return 1
        return sum((-1)**(t+1)*entry(z[0],z[t])*pf(z[1:t]+z[t+1:])
                   for t in range(1,len(z))) % Q

    def observe(rows, cols):
        key = base.difference(rows).union(cols)
        if key in data:
            return
        z = list(rows)+list(cols)
        w = pf(z)**2 * common
        for v in z:
            w = w*wt[v] % Q
        assert w % p
        data[key] = w

    def separates(i,l,z):
        return (m[i,z]-m[l,z]) % p != 0

    if case < 0:
        # Only the pairs that remove both changed rows need checking.
        u,v = next((u,v) for u,v in combinations(I,2) if B[u][v])
        for h,k in combinations(X,2):
            orig = (m[u,h]*m[v,k]-m[u,k]*m[v,h])**2 % Q
            now = pf([u,v,h,k])**2 % Q
            assert orig == now or (orig % p == 0 and now % p == 0)
    for i in I:
        for z in X:
            observe([i],[z])
    for i in I[1:]:
        h = next(z for z in X[1:] if separates(i,a,z))
        for z in X[1:]:
            observe([a,i],[z, x if separates(i,a,z) else h])
    for i,l in combinations(I,2):
        z = next(w for w in X[1:] if separates(i,l,w))
        observe([i,l],[x,z])
        if s<j:
            observe([a,b],[x,z])
        elif z!=y:
            k = next(c for c in I if separates(c,i,y))
            observe([i,l],[y,z])
            observe([i,l,k],[x,y,z])

    # The only exterior information delivered is a positive label.
    assert H[x,y] % p
    if case < 0:
        # Even every one- and two-swap unit observation has stayed
        # unchanged, because the only affected 2-by-2 square is a nonunit.
        try:
            verify(p,j,I,X,data,base.union([x,y]))
        except ValueError as exc:
            assert str(exc)=="triple mismatch"
        else:
            raise AssertionError("an altered block was not detected")
    else:
        R = verify(p,j,I,X,data,base.union([x,y]))
        factor = pow(B[a][b]//p**s, -1, Q) if s<j else 1
        assert R == [[v*factor%Q for v in row] for row in B]
    assert len(data) <= 1+3*n*len(X)+3*n*(n-1)//2
    return len(data)


if __name__ == "__main__":
    rng = Random(125251601)
    pos = neg = largest = 0
    for p,j in [(5,2),(5,4),(7,3),(11,4)]:
        for n in (2,3,4,5,7,9,13,16,17,29,39):
            for case in sorted({1,j-1,j}):
                largest = max(largest, check(p,j,n,rng,case))
                pos += 1
            if n>p-1:
                check(p,j,n,rng,-1)
                neg += 1
    print("verified sparse certificates", pos)
    print("rejected hidden entries by a triple", neg)
    print("largest number of unit readings", largest)
