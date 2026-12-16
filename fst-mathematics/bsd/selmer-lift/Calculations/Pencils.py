"""Construct skew-Hermitian matrices for a polynomial G with p-integral
rational coefficients and verify polynomial identities by exact interpolation.
A polynomial is a dict {power: coefficient}. The caller supplies an odd prime.
The empty specialization of a unit series is treated separately below.
"""
from fractions import Fraction as Q
from math import lcm
from random import Random


def build(p, G, c, e):
    """Return (matrix, scalar). Its determinant ideal is (G).
    With no finite pairs and c=0, (G)=(1); we return the empty matrix
    and a scalar of None, denoting that only the ideal is matched.
    """
    G = {k:Q(x) for k,x in G.items() if x}
    if not G or p<3 or p%2==0 or type(c)!=int or c<0:
        raise ValueError("parameters")
    if any(type(x)!=int or x<1 for x in e) or tuple(sorted(e,reverse=True))!=tuple(e):
        raise ValueError("finite lengths")
    if any(type(k)!=int or k<c or (k-c)%2 for k in G):
        raise ValueError("degree or parity")
    if any(z.denominator%p==0 for z in G.values()):
        raise ValueError("nonintegral coefficient")
    m=len(e)
    scale = Q(1)
    if c==0:
        if not G.get(0):
            raise ValueError("zero constant term")
        scale = p**(2*sum(e))/G[0]
        if scale.numerator%p==0 or scale.denominator%p==0:
            raise ValueError("total length")
        if not m:
            return [], None
    n = 2*m+c
    a = [[{} for j in range(n)] for i in range(n)]

    def edge(i, w):
        if w is None:
            a[i][i+1] = {1:1}
            a[i+1][i] = {1:1}
        else:
            a[i][i+1] = {0:p**w}
            a[i+1][i] = {0:-p**w}

    # c > 0: put c-1 copies of S first, then an odd chain.
    # c = 0: the first position is the leading S of an even chain.
    for i in range(c-1 if c else 1):
        a[i][i] = {1:1}
    for i,w in enumerate(e):
        j = c+2*i
        if j>0:
            edge(j-1,None)
        edge(j,w)
    for k,x in G.items():
        if k==0:
            continue
        i = min((k-c)//2,m)
        j = c+2*i-1
        power = k-(c+2*i)+1
        sign = (-1)**(i if c else i-1)
        z = sign*x*scale/p**(2*sum(e[i:]))
        if z.denominator%p==0:
            raise ValueError("coefficient below tail")
        a[j][j][power] = z
    return a,scale


def det(b):
    """Unstructured fraction-free elimination over Z, with row pivoting."""
    b=[r[:] for r in b]
    D=1
    n=len(b)
    if n==0:
        return 1
    sign=1
    for i in range(n-1):
        if not b[i][i]:
            h=next((k for k in range(i+1,n) if b[k][i]),None)
            if h is None:
                return 0
            b[i],b[h]=b[h],b[i]
            sign=-sign
        for k in range(i+1,n):
            for j in range(i+1,n):
                z=b[i][i]*b[k][j]-b[i][j]*b[k][i]
                b[k][j],r=divmod(z,D)
                assert r==0
        D=b[i][i]
    return sign*b[-1][-1]


def verify(p,G,c,e):
    a,scale=build(p,G,c,e)
    n=len(a)
    if n==0:
        assert not c and not e and G[0]%p
        return 0
    assert n==c+2*len(e)
    for i,row in enumerate(a):
        for j,g in enumerate(row):
            assert all(Q(z).denominator%p for z in g.values())
            assert {k:-v*(-1)**k for k,v in g.items()}==a[j][i]
            expected=0
            if min(i,j)>=c and (min(i,j)-c)%2==0 and abs(j-i)==1:
                expected=(j-i)*p**e[(min(i,j)-c)//2]
            assert g.get(0,0)==expected
    degree=max(max(G),sum(max((max(g,default=0) for g in row),default=0)
                          for row in a))
    den=lcm(*(Q(v).denominator for row in a for g in row for v in g.values()))
    def evaluate(g,x):
        return sum(z*x**k for k,z in g.items())
    # D+1 distinct integers prove equality up to degree D.
    for x in range(-degree//2, -degree//2+degree+1):
        b=[[int(evaluate(g,x)*den) for g in row] for row in a]
        assert det(b)==scale*evaluate(G,x)*den**n
    return degree+1


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rng=Random(625)
    cases=points=failures=0
    for p in (3,5,7,13):
        for c in range(7):
            for m in range(5):
                for _ in range(3):
                    e=sorted((rng.randint(1,6) for i in range(m)),reverse=True)
                    G={c+2*i:rng.choice([1,-1,2,-2])*
                       p**(2*sum(e[i:])+rng.randint(0,2)) for i in range(m+3)}
                    if c==0:
                        G[0]=rng.choice([1,-1,2,-2])*p**(2*sum(e))
                    else:
                        for i in range(rng.randrange(m+3)):
                            del G[c+2*i]
                    points+=verify(p,G,c,e)
                    cases+=1
                    # Break an initial or intermediate valuation bound.
                    if m:
                        T=G.copy()
                        h=0 if c else rng.randrange(m)
                        T[c+2*h]=p**(2*sum(e[h:])-1)
                        try:
                            build(p,T,c,e)
                            raise AssertionError("tail failure undetected")
                        except ValueError:
                            failures+=1
    print("pencils",cases,"evaluation points",points,"negative controls",failures)
    for lengths in [(2,),(1,1)]:
        print("625+S^4",lengths,"points",verify(5,{0:625,4:1},0,lengths))
