from sage.all import EllipticCurve, GF, pari
for N in (1246,2724):
    E=EllipticCurve([1,1,0,-10688904,-13455247360] if N==1246 else [0,-1,0,-149,753])
    print(N,E.a_invariants(), E.discriminant(), E.c_invariants(),E.root_number(),E.ap(5))
    print(E.tamagawa_product(),E.conductor(),pari.ellglobalred(pari.ellinit(E.a_invariants())))
    for q in E.conductor().prime_divisors():
       t=E.local_data(q,algorithm='generic')
       print(q, t.kodaira_symbol(),t.tamagawa_number(),t.conductor_valuation(),t.discriminant_valuation())
    for q in ([2251,2851,3851,4651,9851,18451] if N==1246 else [251,601,751,1801,2851,4051,17401]):
       print(q,E.change_ring(GF(q)).abelian_group().invariants(),E.ap(q))