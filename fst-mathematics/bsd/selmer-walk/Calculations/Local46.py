"""Short arithmetic checks for the component-group example in Section 5."""
from math import gcd
import sys


def main():
    a, b, c, d, e = 1, -1, 0, -170, -812
    b2, b4, b6 = a*a + 4*b, 2*d + a*c, c*c + 4*e
    b8 = a*a*e + 4*b*e - a*c*d + b*c*c - d*d
    disc = -b2*b2*b8 - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6
    c4 = b2*b2 - 24*b4
    assert disc == 2**5 * 23**2 and c4 == 8169 and gcd(disc,c4)==1
    print("Cremona 46a2, LMFDB 46.a1", disc, c4)
    # Node at the origin modulo 2. Tangent cone y^2 + x*y + x^2.
    assert c%2 == d%2 == e%2 == 0
    assert all((y*y + a*x*y - b*x*x)%2 for x,y in [(1,0),(0,1),(1,1)])
    print("no nonzero tangent direction over F2")
    for p,n in [(3,4),(5,2),(11,10)]:
        points = [(x,y) for x in range(p) for y in range(p)
                  if (y*y+a*x*y+c*y-x**3-b*x*x-d*x-e)%p==0]
        assert len(points)+1 == n
        print(p, n, p+1-n)
    assert ((3+1-4)**2-12)%5 in (2,3) and (11+1-10)%5 == 2 and 10%25 != 0
    # Fixed geometric components for the nonsplit I5 fibre at 2.
    for degree in (1, 2, 5, 25):
        fixed = [t for t in range(5) if ((-1)**degree-1)*t%5==0]
        assert len(fixed) == (5 if degree%2==0 else 1)
        print("degree",degree,"fixed components",len(fixed))


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions")
    main()
