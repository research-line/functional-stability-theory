from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def invariants(a2, a3, a4, a6):
    # Our model has a1 = 0.
    b2, b4, b6 = 4*a2, 2*a4, a3*a3+4*a6
    b8 = a2*b6-a4*a4
    return (b2**2-24*b4, -b2**3+36*b2*b4-216*b6,
            -b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6)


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


if __name__ == "__main__":
    curve2724()
