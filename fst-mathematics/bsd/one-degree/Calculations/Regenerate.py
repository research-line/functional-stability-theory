from sage.all import EllipticCurve, P1List, QQ, ZZ, lcm
from pathlib import Path
import math, hashlib
Cs={1246:[1,1,0,-10688904,-13455247360],2724:[0,-1,0,-149,753]}
def build(N,lib):
    E=EllipticCurve(Cs[N])
    phi=E.modular_symbol(sign=1,implementation=lib)
    P=P1List(N)
    m={}
    def at(num,den):
        return phi(QQ(num)/den) if den else ZZ(0)
    for i,(c0,d0) in enumerate(P):
        a,b,c,d=map(int,P.lift_to_sl2z(i))
        assert a*d-b*c==1 and (c*d0-d*c0)%N==0
        m[(int(c0),int(d0))]=at(a,c)-at(b,d)
    print(N,lib,len(m),min(m.values()),max(m.values()),lcm([v.denominator()for v in m.values()]),phi(QQ(0)))
    def bycf(a,n):
        c,d=0,1
        z=m[1,0]
        x,y=n,a
        while y:
            q,r=divmod(x,y); x,y=y,r
            c,d=d,c+q*d
            z+=m[tuple(P.normalize(d,c))]
        return z
    for n in (31,146,1017,2047,22622751):
        for a in range(1,317,7):
            if math.gcd(n,a)==1: assert bycf(a%n,n)==at(a,n)
    scale=int(lcm([v.denominator()for v in m.values()]))
    table=f'{N} {scale} {len(m)}\n'+''.join(f'{c} {d} {int(scale*x)}\n'for(c,d),x in sorted(m.items()))
    return m,table
for N in Cs:
    a,table=build(N,'eclib')
    b,second=build(N,'sage')
    assert a==b and table==second
    h=hashlib.sha256(table.encode()).hexdigest()
    print('sha256',h)
    f=Path(f'Manin{N}.txt')
    assert f.resolve()==Path.cwd()/f
    if f.exists():assert f.read_bytes()==table.encode()
    else:f.write_bytes(table.encode())
