"""Sharp compatibility tests in the skew-Hermitian determinant model.

Inputs are d = order at S=0 and v[i] = valuation of the coefficient at
d+2*i. A zero coefficient is None. Missing coefficients are treated as zero.
For an infinite series, include enough terms to determine g(1),...,g(J).
All observations and returns are base-p logarithms of group sizes.
Uses only Python's standard library. See README.md for examples.
"""


def _input(d, v, J):
    if not all(type(i) is int and i>=0 for i in [d, J]) or not J:
        raise ValueError("d must be nonnegative and J positive")
    if not v or v[0] is None or any(t is not None and
            (type(t) is not int or t<0) for t in v):
        raise ValueError("v needs a finite initial valuation")
    if d == 0 and v[0] % 2:
        raise ValueError("odd nonzero constant-term valuation")


def coranks(d):
    """Call after validating d. The range is empty past d."""
    return range(0, 1) if d==0 else range(2-d%2, d+1, 2)


def envelope(d, v, J):
    _input(d, v, J)
    affines = [(i, u//2) for i, u in enumerate(v) if u is not None]
    return (0,) + tuple(d*t + 2*min(z+i*t for i,z in affines)
                        for t in range(1, J+1))


def horizon(d, v, c=None):
    """Least sufficient exponent for all diagrams, zero if already unique.
    None as result means no finite exponent works. The argument v must
    give v[0] and, when d=0, v[1] (omit the latter only if zero coefficient).
    """
    _input(d, v, 1)
    if c is None:
        c = coranks(d)[0]
    if c not in coranks(d) or type(c) is not int:
        raise ValueError("inadmissible corank")
    if d:
        return v[0]//2 if c == d else None
    h = v[0]//4
    return h if len(v)==1 or v[1] is None else min(h,v[1]//2)


def _arg(b, a, J):
    if type(b) is not int or type(a) is not int or not 1<=a<=b<=J:
        raise ValueError("expected 1 <= a <= b <= J")


def endpoints(d, v, c, b, a):
    """Unconditioned extrema for the single transition (b,a), fixed c."""
    _arg(b, a, b)
    M = envelope(d, v, b)
    if c not in coranks(d) or type(c) is not int:
        raise ValueError("inadmissible corank")
    k = b-a
    q,r = divmod((M[b]-d*b)//2, b)
    upper = d*a+2*(q*a+max(0,r-k))
    lower = c*a if d else 2*min(a,(v[0]-M[k])//2)
    return lower, upper


def group(b, a, lengths):
    """Encode the image group by its positive lengths, repetitions included."""
    _arg(b,a,b)
    lengths = tuple(lengths)
    if any(type(t) is not int or not 1<=t<=a for t in lengths):
        raise ValueError("image lengths must be between 1 and a")
    return tuple((b-a+i, 1, n, n) for i in range(1,a+1)
                 for n in [sum(x>=i for x in lengths)])


class Model:
    """A fixed series, corank c and horizon J. Use windows (b,a,low,high).

    Either endpoint can be None for an unbounded interval. The result of
    least is the componentwise smallest lambda vector, indexed from zero.
    The method representatives returns ONE finite list realizing the data,
    one length per equal pair, excluding the c infinite columns.
    """

    def __init__(self, d, v, c, J):
        self.M = envelope(d, v, J)
        self.d, self.v, self.c, self.J = d,tuple(v),c,J
        if c not in coranks(d) or type(c) is not int:
            raise ValueError("inadmissible corank")
        self.H = tuple((w-c*i)//2 for i,w in enumerate(self.M))

    def least(self, windows=()):
        """Return None exactly for inconsistent observations."""
        J,c = self.J,self.c
        edges = []
        for b,a,low,high in windows:
            _arg(b,a,J)
            if low is not None:
                if type(low) is not int:
                    raise ValueError("nonintegral lower endpoint")
                edges.append((b,b-a,-((c*a-low)//2)))
            if high is not None:
                if type(high) is not int:
                    raise ValueError("nonintegral upper endpoint")
                edges.append((b-a,b,-((high-c*a)//2)))
        x = [0]*(J+1)
        while True:
            prev = x.copy()
            for i in range(1,J+1):
                x[i] = max(x[i], x[i-1])
            for i in range(1,J):
                x[i] = max(x[i], (x[i-1]+x[i+1]+1)//2)
            if self.d==0:
                x[J] = max(x[J], min(self.v[0]//2, x[J-1]+1))
            for i,k,z in edges:
                x[i] = max(x[i], x[k]+z)
            if any(u>h for u,h in zip(x,self.H)):
                return None
            if prev==x:
                return tuple(c*t+2*u for t,u in enumerate(x))

    def representatives(self, lambdas):
        """Pass the output of least. Return None if that output was None."""
        if lambdas is None:
            return None
        if len(lambdas)!=self.J+1 or self.least(
                (t,t,z,z) for t,z in enumerate(lambdas) if t)!=tuple(lambdas):
            raise ValueError("infeasible profile")
        w = [(a-b-self.c)//2 for a,b in zip(lambdas[1:],lambdas)]
        # A table of column counts gives the conjugate partition.
        e = [sum(n>=i for n in w) for i in range(1,w[0]+1)]
        if self.d==0 and 2*sum(e)<self.v[0]:
            e[0] += self.v[0]//2-sum(e)
        return tuple(e)

    def spectrum(self, b, a, windows=()):
        """Empty, or an exact progression of step 2 after conditioning."""
        _arg(b,a,self.J)
        windows = tuple(windows)
        start = self.least(windows)
        if start is None:
            return range(0)
        low, high = endpoints(self.d,self.v,self.c,b,a)
        point = start[b]-start[b-a]
        x,y = low,point
        while x<y:
            mid = x+2*((y-x)//4)
            if self.least(windows+((b,a,None,mid),)) is None:
                x = mid+2
            else:
                y = mid
        floor = x
        x,y = point,high
        while x<y:
            mid = y-2*((y-x)//4)
            if self.least(windows+((b,a,mid,None),)) is None:
                y = mid-2
            else:
                x = mid
        return range(floor, x+1, 2)


if __name__=="__main__":
    # p^6 + S^6
    m = Model(0,[6,None,None,0],0,3)
    print("upper",m.M,"least",m.least())
    for i in m.spectrum(3,1):
        conditions = [(3,1,i,i)]
        for j in m.spectrum(3,2,conditions):
            z = m.least(conditions+[(3,2,j,j)])
            print("images",i,j,"profile",z,"pairs",m.representatives(z))
    print("inconsistent",m.least([(3,1,0,0),(3,2,4,4)]))
    print("group observation",m.least(group(3,2,[1,1])))
    print("rounding",envelope(0,[4,1,0],3))
    for name,d,v,c in [("1246b1",0,[2,0],0),
                       ("321398d1",0,[4,0],0),("2724a1",2,[0],2)]:
        m = Model(d,v,c,5)
        print(name,m.least(),[list(m.spectrum(b,1)) for b in range(1,6)])
