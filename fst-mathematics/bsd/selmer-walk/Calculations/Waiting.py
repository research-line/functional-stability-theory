"""Renewal, rank-chain checks, and interval certificates using exact rationals."""
from fractions import Fraction as F
from collections import defaultdict
from math import prod
import sys
if not __debug__:
    sys.exit("Enable assertions")


def sequence(n,p,steps):
    live, all_mass = {n:F(1)}, {n:F(1)}
    first, visits = [], []

    def next_state(dist):
        out = defaultdict(F)
        for r,v in dist.items():
            up = F(1,p**r)
            out[r+1] += up*v
            if r:
                out[r-1] += (1-up)*v
        return out
    for t in range(n+2*steps+1):
        f = live.pop(0,F(0))
        v = all_mass.get(0,F(0))
        if t>=n and (t-n)%2 == 0:
            s = (t-n)//2
            first.append(f)
            visits.append(v)
            expected = prod(1-F(1,p**i) for i in range(1,2*s,2))
            expected *= prod(1-F(1,p**i) for i in range(2*s+1, 2*s+n+1))
            assert expected == v
        else:
            assert f == v == 0
        live = next_state(live)
        all_mass = next_state(all_mass)
    return first, visits


def renewal():
    count = 0
    for p in (5,7,11):
        u = sequence(0,p,12)[1]
        for n in range(17):
            f, v = sequence(n,p,12)
            for s in range(13):
                assert v[s] == sum(f[i]*u[s-i] for i in range(s+1))
                assert 1-sum(f[:s+1]) < F(58,100)*F(68,100)**s
                count += 1
    print("exact renewal and tail checks", count)


def box(title, a, b, digits=12):
    k = 10**digits
    x = int(a*k)
    y = int(b*k)+1
    assert y-x == 1 and x < a*k <= b*k < y
    def fmt(z):
        return f"{z//k}.{z%k:0{digits}d}"
    print(title,fmt(x),fmt(y))


def intervals(p=5,k=32):
    q = F(1,p)
    c = prod(1-q**(2*i-1) for i in range(1,k+1))
    box("unit probability", c*(1-q**(2*k+1)/(1-q*q)),c)
    d = 0
    for i in range(1,k+1):
        t = 2
        for a in range(i,i+k):
            t *= F(1,p**a-1)
            d += t
    # Missed terms with i<=k use another factor <=1/4 at each step.
    # Those with i>k first cost <=2*(5/4)*q^i, later factors <=1/24.
    err = F(2*k,4**(k+1))*F(4,3)+F(48,23)*F(5,4)*q**(k+1)/(1-q)
    box("ideal limiting mean excess",d,d+err)

    def g(z):
        assert 4 <= z <= 5
        a = 1/(1-z)
        m = F(1)
        for i in range(1,k+1):
            m *= 1-q**(2*i)
            a += q**i/(m*(1-z*q**(2*i)))
        return a

    err = F(24,23)*F(5,4)*q**(k+1)/(1-q)
    # On (1,25) the function increases. Locate its first zero.
    unit = 10**12
    a,b = 4*unit,5*unit
    while b-a>1:
        m = (a+b)//2
        if g(F(m,unit)) < 0:
            a = m
        else:
            b = m
    assert g(F(a,unit))+err < 0 < g(F(b,unit))
    print("rho", f"4.{a-4*unit:012d}",f"4.{b-4*unit:012d}")


if __name__ == "__main__":
    renewal()
    intervals()
