"""SageMath 10.8. Two unsuccessful auxiliary-prime tests.
The pair sums are recorded computations using Sage's numerical
modular-symbol engine. They are not needed in a theorem."""
from hashlib import sha256
from sage.all import EllipticCurve, GF, QQ, ZZ, pari, primitive_root

if not __debug__:
    raise RuntimeError("Enable assertions")


def local():
    models = {
        1246: [1, 1, 0, -10688904, -13455247360],
        2724: [0, -1, 0, -149, 753],
        321398: [1, -1, 0, -1531069681, -23060083371235],
    }
    for N, model in models.items():
        E = EllipticCurve(model)
        assert E.conductor() == N
        print("model", N, model, E.discriminant(), E.c_invariants(), E.root_number(), E.ap(5))
        print("Tamagawa", E.tamagawa_product())
        assert E.tamagawa_product() % 5 and E.root_number() == 1
        for q in E.conductor().prime_divisors():
            t = E.local_data(q, algorithm="generic")
            print("local", q, t.kodaira_symbol(), t.tamagawa_number(),
                  t.conductor_valuation(), t.discriminant_valuation(), E.ap(q))
        mu = E.modular_symbol(implementation="num")
        print("plus at 0", mu(QQ(0)))
        for d in (5, 25):
            values = mu.all_values_for_one_denominator(d)
            n = d // 5
            seq = [sum(2*values[QQ(pow(2, k+n*t, d))/d] for t in range(4)) for k in range(n)]
            print("twice plus", d, seq)
    return E, mu


def logs(q):
    g = int(primitive_root(q))
    out = {pow(g, j, q): j % 5 for j in range(q-1)}
    assert len(out) == q-1
    print("generator", q, g)
    return out


def pairs(E, mu):
    for q in (71, 191, 401):
        A = E.change_ring(GF(q)).abelian_group().invariants()
        assert q % 5 == 1 and sum(int(k % 5 == 0) for k in A) == 1
        print("group", q, E.ap(q), A)
    for a, b, goal, digest in (
        (71, 191, 385510, "0472d729b91cdcc1c7552c2a8654c99126ad6b41b825d09385f16557c4291e40"),
        (71, 401, 1450920, "eb482dd6a9a66c0c33c522a6c54587e8b7168bed5b14f4802e7a20f902de8fcb"),
    ):
        left, right = logs(a), logs(b)
        fields = mu.all_values_for_one_denominator(a*b)
        assert len(fields) == (a-1)*(b-1)
        assert all(r.denominator() == a*b and 2*x in ZZ for r, x in fields.items())
        data = sorted((int(r.numerator()), int(2*x)) for r, x in fields.items())
        block = "".join("%d %d\n" % pair for pair in data)
        h = sha256(block.encode()).hexdigest()
        assert h == digest
        cells = [[0]*5 for _ in range(5)]
        for t, z in data:
            cells[left[t % a]][right[t % b]] += z
        total = sum(i*j*cells[i][j] for i in range(5) for j in range(5))
        assert total == goal and total % 5 == 0
        print("pair", a*b, len(data), h)
        print("table", cells)
        print("sum", total, "modulo 5", total % 5)


if __name__ == "__main__":
    pari.allocatemem(2**28, 2**32, silent=True)
    pairs(*local())
