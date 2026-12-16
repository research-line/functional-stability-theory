"""Independent coefficient counts, sign bounds and real modular symbols.
Python 3.11+ and python-flint. No curve tables or modular symbol libraries.
The model is y^2+xy = x^3-x^2-1531069681*x-23060083371235 (first curve),
and y^2 = x^3-x^2-149*x+753 (second curve)."""
from fractions import Fraction as F
from math import comb, gcd
from flint import arb, ctx, fmpq

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec = 192
A0 = (1, -1, -1531069681, -23060083371235)
A2 = (0, -1, -149, 753)


def coeffs(A, N, L):
    u, v, w, z = A
    B = u * u + 4 * v

    def trace(p):
        if p == 2:
            return p - sum((y*y + u*x*y - (x**3 + v*x*x + w*x + z)) % p == 0
                           for x in range(p) for y in range(p))
        sq = [-1] * p
        sq[0] = 0
        for x in range(1, (p+1)//2):
            sq[x*x % p] = 1
        b, c, d = B % p, (4*w) % p, (4*z) % p
        return -sum(sq[(((4*x + b)*x + c)*x + d) % p] for x in range(p))

    # Process one prime at a time; c[i] known for integers with smaller
    # largest prime factor. Combine only with powers of a new prime.
    c = [0, 1] + [None]*(L-1)
    for p in range(2, L+1):
        if c[p] is not None:
            continue
        a = trace(p)
        assert a*a <= 4*p and (N % p or abs(a) <= 1)
        k, b, r = p, a, 1
        while k <= L:
            for i in range(1, L//k+1):
                if i % p and c[i] is not None:
                    assert c[k*i] is None
                    c[k*i] = b*c[i]
            k, b, r = k*p, a*b-(p if N % p else 0)*r, b
    assert all(x is not None and abs(x) <= 2*i for i, x in enumerate(c))
    return c


def bounds():
    m = 60
    c = coeffs(A2, 2724, m)
    u, v = F(5, 6), F(8, 9)
    q0 = (-2*arb.pi()/arb(2724).sqrt()).exp()
    assert arb(fmpq(5,6)) < q0 < arb(fmpq(8,9))
    low = 1 + sum(min(0, c[i])*u**(i-1)/i for i in range(2, m+1)) - 2*u**m/(1-u)
    high = 1 + sum(min(0, c[i])*u**(i-1)+max(0, c[i])*v**(i-1)
                   for i in range(2, m+1)) + 2*v**m*(m+1-m*v)/(1-v)**2
    print("2724a1 first 60 Fourier coefficients:", *c[1:])
    print("lower bound", low)
    print("upper bound", high)
    print("intervals scaled by 1000", low*1000//1, high*1000//1)
    assert low > F(1,5) and high < -F(1,2)


def real_period():
    u, v, w, z = A0
    b = 4*v + u*u

    def cubic(x):
        return ((4*x+b)*x+4*w)*x+4*z

    disc = 72*b*w*z - b**3*z + b*b*w*w - 64*w**3 - 432*z*z
    assert disc == -2**31 * 7**9 * 11**5 * 2087
    assert gcd(b*b-48*w, disc) == 1
    # Unique real root of the completed cubic by rational bisection.
    lo, hi = F(30000), F(60000)
    assert cubic(lo) < 0 < cubic(hi)
    for _ in range(210):
        mid = (lo+hi)/2
        if cubic(mid) < 0:
            lo = mid
        else:
            hi = mid
    def ball(x):
        return arb(fmpq(x.numerator, x.denominator))
    root = ball(lo).union(ball(hi))
    C, B = 3*root**2 + root*b/2 + w, 3*root + fmpq(b,4)
    t = arb(1)/2 - B/(4*C.sqrt())
    assert C > 0 and 0 < t < 1
    return arb.pi()/C.sqrt().sqrt()/arb(1).agm((1-t).sqrt())


def symbols():
    N, L = 321398, 50000
    c = coeffs(A0, N, L)
    assert [c[q] for q in (2,7,11,2087)] == [-1,-1,-1,1]
    assert [c[q] for q in (3,5,17)] == [3,2,3]
    for ell, q in zip((2,3,5,7,11,13,17,19,37,43,67,163), (3,5,3,5,3,17,3,5,17,5,5,5)):
        assert q != ell and N % q
        assert all((x*x - c[q]*x + q) % ell for x in range(ell))
    om = real_period()
    print("period", om.str(24))
    for m in (1, 5, 25):
        q = (-2*arb.pi()/(m*arb(N).sqrt())).exp()
        tail = 2*q**(L+1)/(1-q)
        assert tail < arb("0.000002")
        # Group by residue before taking cosines.
        f = [arb(0) for _ in range(m)]
        term = arb(1)
        for i in range(1, L+1):
            term *= q
            if c[i]:
                f[i % m] += term*c[i]/i
        cs = [arb(fmpq(2*j, m)).cos_pi() for j in range(m)]
        sm = [sum(f[j]*cs[(a*j) % m] for j in range(m)) + arb(0, tail.upper())
              for a in range(m)]
        vals = {}
        for a in range(m):
            if gcd(a, m) != 1:
                continue
            d = pow(a*N, -1, m)
            value = (sm[a]+sm[d])*2/om
            z = value.unique_fmpz()
            assert z is not None and (value-int(z)).abs_upper() < arb("0.001")
            vals[a] = int(z)
        print("m", m, "twice the plus symbol, increasing unit residues", *vals.values())
        if m == 1:
            assert vals[0] == 1250
            continue
        n = m//5
        row = [sum(vals[pow(2, k+n*j, m)] for j in range(4)) for k in range(n)]
        co = [sum(x*comb(k,j) for k,x in enumerate(row)) % 5 for j in range(n)]
        print("coset sums", row, "T coefficients mod 5", co)
        if m == 5:
            assert row == [0]
        else:
            assert row == [-1404, -10, -2172, -10, -1404] and co == [0,0,4,4,1]


if __name__ == "__main__":
    bounds()
    symbols()
