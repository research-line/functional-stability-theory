"""Conditional test from Theorem B. Rational Laurent input, symbolic Y.
With no arguments run the examples. Otherwise read the JSON file given
as first argument. A monomial is [coefficient, a, b, [[i,j], ...]],
meaning coefficient * tau^a * Omega^b * product Y_ij (indices from one).
The coefficient is an integer or a rational number written as a string.
Uses only the Python standard library. See README.md for hypotheses."""
import json
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import permutations

if not __debug__:
    raise RuntimeError("Enable assertions")


def add(p, k, v):
    p[k] = p.get(k, 0) + v
    if not p[k]:
        del p[k]


def degree(f):
    # Sparse expansion. Every monomial is evaluated in the same symbolic
    # direction; cancellation is assessed only after the sum is complete.
    total = {}
    for factors, c in f.items():
        w = {((), ()): c}
        for i,j in factors:
            v = {}
            for (mat, z), coeff in w.items():
                add(v, (mat+((i,j),), z), coeff)
                add(v, (mat, tuple(sorted(z+(i,j)))), coeff)
            w = v
        for label, coeff in w.items():
            add(total, label, coeff)
    return max(len(z)//2 for _,z in total)


def classify(terms):
    parts = defaultdict(dict)
    for c, a, b, pairs in terms:
        if type(a) is not int or type(b) is not int or type(c) not in (int, str):
            raise ValueError("use integer exponents and integer/rational coefficients")
        if not all(type(i) is int and i>=1 and type(j) is int and j>=1 for i,j in pairs):
            raise ValueError("use positive integer indices")
        w = tuple(sorted((min(i,j), max(i,j)) for i,j in pairs))
        add(parts[a,b,len(w)], w, Fraction(c))
    data = [(a,b,j,degree(f)) for (a,b,j),f in sorted(parts.items()) if f]
    bound = max((1+a+max(b,0)+j for a,b,j,d in data), default=0)
    out = {"a,b,j,d": data}
    for cm in (False, True):
        ordinary = all(a>=0 and b+(a if cm else 0)>=d for a,b,j,d in data)
        localized = cm or all(b>=d for a,b,j,d in data)
        label = "CM" if cm else "non-CM"
        out[label] = {"P":ordinary, "P*":localized, "Wan":bound if ordinary else None}
    return out


def determinant(n, a, b):
    for p in permutations(range(1, n+1)):
        sign = (-1)**sum(x > y for i,x in enumerate(p) for y in p[i+1:])
        yield [sign,a,b,list(enumerate(p, 1))]


def examples():
    # Coordinates stand for formal variables all along. These tests do
    # not infer any arithmetic information by rounding real numbers.
    row = [[1,0,1,[[1,1],[2,2]]]]
    for name, expr in (
        ("product times Omega", row),
        ("product times Omega squared", [[1,0,2,row[0][3]]]),
        ("full cancellation", row+[[-1,0,1,row[0][3]]]),
        ("partial cancellation", row+[[-1,0,1,[[2,1],[1,2]]]]),
        ("plus case", row+[[1,0,1,[[1,2],[1,2]]]]),
        ("tau determinant", list(determinant(3,1,0))),
        ("tau/Omega", [[1,1,-1,[]]]),
        ("one sum", [["1/2",1,0,[]], *determinant(3,0,1)]),
    ):
        print(name, json.dumps(classify(expr),separators=(",",":")))
    for n in range(1,7):
        a = classify(determinant(n,0,0))
        c = classify(determinant(n,0,1))
        assert a["a,b,j,d"] == [(0,0,n,1)]
        assert not a["CM"]["P"] and not a["non-CM"]["P*"] and a["CM"]["P*"]
        assert c["CM"]["Wan"] == c["non-CM"]["Wan"] == n+2
    checks = 0
    for a in range(-2,6):
        for b in range(-4,7):
            for d in range(6):
                terms = [[1,a,b,[[1,1]]*d]]
                v = classify(terms)
                for cm in (False,True):
                    # Enumerate expressions in Omega, tau, Omega*h,
                    # and in the CM case beta=tau/Omega and tau*h.
                    lengths = []
                    for k in range(d+1):
                        for beta in range(max(a+1, 0)):
                            if not cm and (beta or d-k):
                                continue
                            power_t = a-(d-k)-beta
                            power_o = b-k+beta
                            if min(power_t,power_o) >= 0:
                                lengths.append(2*d+power_t+power_o+beta)
                    test = v["CM" if cm else "non-CM"]
                    assert test["P"] == bool(lengths)
                    assert test["Wan"] == (1+min(lengths) if lengths else None)
                    checks += 1
    print("determinant sizes 1 to 6 and",checks,"allocation tests passed")


if __name__ == "__main__":
    if len(sys.argv)==1:
        examples()
    else:
        with open(sys.argv[1], encoding="utf-8") as f:
            print(json.dumps(classify(json.load(f)), indent=2))
