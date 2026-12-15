"""Summarize the two independent enumerations for E = 2724a1.
Run python -B PrimeStats.py FILE.tsv. A row is q,m,j,u,v.
"""
from collections import Counter
import hashlib
from pathlib import Path
import sys
from math import comb

SHA = "26d1defe826a95de07f410495e64a9e7aece140e13e6b0890fd619a5231f4c60"


def val(x, j):
    d = 0
    while d < j and x % 5 == 0:
        d += 1
        x //= 5
    return d


def main(file):
    raw = Path(file).read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(raw).hexdigest() == SHA
    rows = [tuple(map(int, x.split())) for x in raw.splitlines()]
    assert len(rows) == 391329
    assert all(r[0] < s[0] for r, s in zip(rows, rows[1:]))
    assert all(q % 5 == 1 and 2724 % q and (m-q-1)**2 <= 4*q
               for q, m, j, u, v in rows)
    print("q, #E(Fq), maximum tested level, coordinates")
    for row in rows:
        if row[0] in (11, 31, 101, 251, 601, 751, 1801, 2851, 4051, 17401, 16932701):
            print(*row)
    print("good primes", len(rows), "noncyclic 5-Sylow", sum(r[2] == -1 for r in rows))
    endpoints = [q for q,m,k,u,v in rows if q%25==1 and q<=16932701]
    assert len(endpoints)==54336 and sum(q>17401 for q in endpoints)==54233
    print("good primes q=1 mod 25 through 16932701",len(endpoints))
    for j in range(1, 5):
        d = 5**j
        ls = [(q, u % d, v % d) for q, m, k, u, v in rows if k >= j]
        c = Counter((u, v) for q, u, v in ls)
        singles = Counter()
        for (u, v), count in c.items():
            w = min(val(u, j), val(v, j))
            assert w == j or (u == 5**w and v % (5**w) == 0) or (
                v == 5**w and u % (5**(w+1)) == 0)
            singles[w] += count
        pairs = Counter()
        known = Counter()
        cells = list(c.items())
        for h, ((u, v), mult) in enumerate(cells):
            for i in range(h+1):
                (a, b), z = cells[i]
                weight = comb(mult, 2) if i == h else mult*z
                e = val(u*b-v*a, j)
                pairs[min(j, 2*e)] += weight
                if any(x % 5 for x in (a, b, u, v)):
                    known[e] += weight
        assert sum(pairs.values()) == comb(len(ls), 2)
        assert sum(known.values()) == comb(len(ls), 2) - comb(len(ls)-singles[0], 2)
        print("j", j, "admissible", len(ls), "projective rows", len(c))
        print("singleton depth", [singles[h] for h in range(j+1)])
        print("first at each depth", [next((q for q, u, v in ls
                if min(val(u, j), val(v, j)) == h), None) for h in range(j+1)])
        print("pair valuation", [pairs[h] for h in range(j+1)], "total", sum(pairs.values()))
        print("pair type (e,e) with a primitive row", [known[h] for h in range(j+1)])
        print("other pairs", sum(pairs.values()) - sum(known.values()))
        if j == 2:
            data = [(q,u,v) for q,u,v in ls if q in (251,601,751,1801,2851,4051,17401)]
            target = {(251,601):18,(251,751):11,(601,751):0,(251,1801):0,
                      (601,1801):0,(751,1801):0,(251,2851):0,(601,2851):14,
                      (751,2851):3,(1801,2851):0,(251,4051):11,(601,4051):2,
                      (751,4051):24,(1801,4051):0,(2851,4051):3,(251,17401):3,
                      (601,17401):9,(751,17401):13,(1801,17401):0,(2851,17401):19,
                      (4051,17401):17}
            vals = {(q,r):min(j, 2*val(u*b-v*a, j))
                    for q,u,v in data for r,a,b in data if q<r}
            assert vals == {key:val(x,j) for key,x in target.items()}
            print("agreement with OD 2724 pair valuations", len(vals))
        if j == 3:
            q, x, y = ls[0]
            assert (q,x,y) == (251,65,1)
            first = {}
            for r, u, v in ls[1:]:
                det = (x*v-y*u)%125
                first.setdefault(min(3, 2*val(det,3)),(r,u,v,det))
            assert first == {0:(192251,1,40,99), 2:(1212251,35,1,30), 3:(1449001,75,5,0)}
            for d,entry in sorted(first.items()):
                print("first partner of 251 with predicted valuation",d,entry)
        if j >= 3:
            print("first example with valuation 2", next(
                ((q,r,u,v,a,b) for q,u,v in ls for r,a,b in ls
                 if q<r and val(u*b-v*a, j) == 1), None))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        sys.exit("Enable assertions and supply a TSV file")
    main(sys.argv[1])
