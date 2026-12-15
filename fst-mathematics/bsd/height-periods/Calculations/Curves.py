"""Arithmetic of the examples and direct checks of bordered determinants.
Uses only Python's standard library. Run with assertions enabled."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions")


def invariants(a2, a3, a4, a6):
    # All three models have a1 = 0.
    b2, b4, b6 = 4*a2, 2*a4, a3*a3+4*a6
    b8 = a2*b6-a4*a4
    return (b2**2-24*b4, -b2**3+36*b2*b4-216*b6,
            -b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6)


def curve37():
    c4, c6, delta = invariants(0, 1, -1, 0)
    assert (c4, c6, delta)==(48, -216, 37)
    assert pow(-c6, 18, 37)==36 and c4%37
    n2 = 1+sum((y*y+y-x**3+x)%2==0 for x,y in product(range(2),repeat=2))
    assert 3-n2==-2
    # pi > 31/10 and a strict lower bound for exp(1).
    assert (2*F(31,10))**2>37
    assert sum(F(1,factorial(i)) for i in range(5))>F(8,3)
    q = F(3,8)
    floor = 1-q-2*q*q/(1-q)
    assert floor==F(7,40)
    print("37a1",c4,c6,delta,"a2",3-n2,"lower bound",floor)


def cm():
    x,y = -4,6
    assert x**3-25*x==y*y and (-x)**3-25*(-x)==-y*y
    x2 = F(3*x*x-25,2*y)**2-2*x
    assert x2==F(1681,144) and x2.denominator>1
    print("CM example x(2P)",x2)


def curve2724():
    delta = invariants(-1,0,-149,753)[2]
    assert delta==-2**8*3**2*227

    def f(x):
        return x**3-x*x-149*x+753

    assert f(-13)==18**2 and f(7)==(-2)**2

    def reduction(p):
        def add(P,Q):
            if P is None or Q is None:
                return P or Q
            x,y=P
            z,w=Q
            if x==z:
                if (y+w)%p==0:
                    return None
                m=(3*x*x-2*x-149)*pow(2*y,-1,p)%p
            else:
                m=(w-y)*pow(z-x,-1,p)%p
            X=(m*m+1-x-z)%p
            Y=(m*(x-X)-y)%p
            assert (Y*Y-f(X))%p==0
            return X,Y

        def times(n,P):
            Q=None
            for _ in range(n):
                Q=add(P,Q)
            return Q

        assert delta%p
        N=1+sum((y*y-f(x))%p==0 for x,y in product(range(p),repeat=2))
        if p==7:
            assert N==13
            print("2724a1",p,N)
            return None
        U=times(N//5,(-13%p,18%p))
        V=times(N//5,(7%p,-2%p))
        assert U and times(5,U) is None
        rows=[i for i in range(5) if times(i,U)==V]
        assert len(rows)==1
        print("2724a1",p,N,U,V,rows[0])
        return N,U,V,rows[0]

    reduction(7)
    a=reduction(11)
    b=reduction(13)
    assert a==(15,(5,8),(5,3),4) and b==(20,(3,5),(7,2),2)
    assert (a[-1]-b[-1])%5


def det(array):
    a=[list(map(F,row)) for row in array]
    s=F(1)
    for i in range(len(a)):
        k=next((k for k in range(i,len(a)) if a[k][i]),None)
        if k is None:
            return 0
        if k!=i:
            a[i],a[k]=a[k],a[i]
            s=-s
        b=a[i][i]
        s*=b
        for line in a[i+1:]:
            m=line[i]/b
            for j in range(i,len(line)):
                line[j]-=m*a[i][j]
    return s


def border():
    # A deterministic integer test, allowing singular M and nonsymmetric
    # minors. No random numbers are used in any estimate in the paper.
    gen=Random(1729)
    def sample():
        return gen.randint(-5,5)
    executed=0
    for n in range(7):
        for case in range(32):
            M=[[sample() for j in range(n)] for i in range(n)]
            if case%2==0 and n:
                M[-1]=M[0][:] if n>1 else [0]
            u=[sample() for _ in range(n)]
            q=[sample() for _ in range(n)]
            w=sample() or 2
            tau=sample() or -1
            X=[[x-F(q[i]*u[j],w) for j,x in enumerate(row)]
               for i,row in enumerate(M)]
            B=[row+[q[i]] for i,row in enumerate(M)]+[u+[w]]
            assert det(B)==w*det(X)
            correction=0
            for i,j in product(range(n),repeat=2):
                sub=[row[:j]+row[j+1:] for l,row in enumerate(M) if l!=i]
                correction+=F(tau*u[j],w)*(-1)**(i+j)*det(sub)*q[i]
            assert tau*det(X)==tau*det(M)-correction
            executed+=1
    print("border and adjugate tests",executed)


if __name__=="__main__":
    curve37()
    curve2724()
    cm()
    border()
