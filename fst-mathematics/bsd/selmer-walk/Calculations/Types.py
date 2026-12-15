"""Cross-check cyclic lengths after bordering by independent Smith reduction.
No external packages. The pseudo-random stress tests have a fixed recurrence.
"""
from itertools import product, combinations_with_replacement
from collections import Counter
import sys
if not __debug__:
    sys.exit("Enable assertions")


def valuation(x, p, j):
    a = 0
    while a < j and x % p == 0:
        a += 1
        x //= p
    return a


def smith(A, p, j):
    """Row and column operations, with no alternation assumption."""
    Q = p**j
    B = [[x % Q for x in row] for row in A]
    ans = []
    while B:
        k, r, c = min((valuation(x, p, j), r, c)
                      for r, row in enumerate(B) for c, x in enumerate(row))
        if k == j:
            ans.extend([j]*len(B))
            break
        if k:
            ans.append(k)
        row = B.pop(r)
        a = p**k
        u = pow(row[c]//a, -1, Q)
        row = [x*u % Q for x in row]
        assert row.pop(c) == a and all(x % a == 0 for x in row)
        for v in B:
            b = v.pop(c)
            assert b % a == 0
            v[:] = [(x-(b//a)*y) % Q for x,y in zip(v,row)]
    return sorted(ans, reverse=True)


def diagonal(p, j, b):
    """Unit blocks included when a length is zero."""
    n = len(b)
    B = [[0]*n for _ in range(n)]
    for i, d in enumerate(b):
        if d == j:
            continue
        if i and B[i][i-1]:
            continue
        assert d == b[i+1]
        B[i][i+1], B[i+1][i] = p**d, -p**d
    return B


def check(p, j, b, u):
    B = diagonal(p, j, b)
    M = [row+[z] for row,z in zip(B,u)] + [[-z for z in u]+[0]]
    act = smith(M,p,j)
    # On a cyclic kernel of order p^d evaluate the border on p^(j-d).
    ds = [(d,valuation(z,p,d)) for d,z in zip(b,u) if d]
    old = 0
    ranks = []
    for a in range(1, j+1):
        s = max([0] + [min(d,a)-v for d,v in ds])
        length = sum(min(a,d) for d,v in ds) + a - 2*s
        ranks.append(length-old)
        assert length == sum(min(a,d) for d in act)
        old = length
    assert ranks == sorted(ranks,reverse=True)
    assert all((k - sum(d>=a for d,v in ds)) in (-1,1)
               for a,k in enumerate(ranks,1))
    assert all(act.count(d)%2 == 0 for d in range(1,j))


def stress():
    cases = 0
    for j in (1,2,3):
        for d in range(j+1):
            for u in product(range(5**j), repeat=2):
                check(5,j,[d,d],u)
                cases += 1
    print("all borders of one block over Z/5^j, 1 <= j <= 3",cases)

    state = 48271
    def rand(k):
        nonlocal state
        state = (state*48271) % 2147483647
        return state % k

    trials = 0
    for p in (5,7,11):
        for j in range(1,9):
            for _ in range(240):
                b = [j]*rand(4)
                for _ in range(rand(6)):
                    b.extend([rand(j)]*2)
                b.sort(reverse=True)
                check(p,j,b,[rand(p**j) for _ in b])
                trials += 1
    print("further borders at p=5,7,11 through level 8",trials)


def transcripts():
    """Enumerate all profiles of the specified sizes, including unpaired types."""
    total = distinct = 0
    for j in range(1,6):
        for n in range(6):
            for inc in combinations_with_replacement(range(1,j+1),n):
                b = inc[::-1]
                seen = {}
                weights = Counter()
                for v in product(*(range(d+1) for d in b)):
                    total += 1
                    mass = 1
                    w = []
                    for x,d in zip(v,b):
                        mass *= 1 if x==d else 4*5**(d-x-1)
                        w.append(min(w[-1] if w else j, x))
                    key = tuple(x for x in w if x)
                    obs = tuple(max([0]+[min(d,a)-x for d,x in zip(b,v)])
                                for a in range(1,j+1))
                    assert seen.setdefault(key,obs) == obs
                    weights[key] += mass
                assert sum(weights.values()) == 5**sum(b)
                for key,multiplicity in weights.items():
                    assert multiplicity*5**sum(key) <= 5**sum(b)
                    assert len(set(key))*(len(set(key))+1) <= 2*sum(key)
                distinct += len(seen)
    print("valuation vectors and distinct transcripts by type", total, distinct)


if __name__ == "__main__":
    stress()
    transcripts()
