"""Scan to the stated endpoints with SageMath. No tables or online data."""
from sage.all import EllipticCurve, GF, prime_range

cases = [
    (1246, [1,1,0,-10688904,-13455247360], [2251,2851,3851,4651,9851,18451]),
    (2724, [0,-1,0,-149,753], [251,601,751,1801,2851,4051,17401]),
]
for N,c,wanted in cases:
    E = EllipticCurve(c)
    candidates = [q for q in prime_range(101,wanted[-1]+1) if q%25==1 and N%q]
    qualified = []
    print("level", N, "tested", len(candidates))
    for q in candidates:
        if E.ap(q)%25!=2:
            continue
        d = tuple(sorted(map(int,E.change_ring(GF(q)).abelian_group().invariants())))
        print(q, E.ap(q), d)
        if sum(1 for r in d if r%5==0)==1:
            qualified.append(q)
        else:
            assert N==2724 and q==101 and d==(10,10)
    assert qualified == wanted
