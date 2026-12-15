# Kurihara numbers at random indices

Lukas Geiger · mathematical supplement to the first preprint · December 2026

The manuscript proves a transfer from a fixed elliptic curve to a random alternating matrix process. This archive checks the linear algebra, the ideal waiting law and one explicit arithmetic example. No simulation is used to prove an asymptotic statement.

## Replay

Unpack the complete archive. Use Python 3.10 or later with assertions enabled. The ordinary Python tests have no package dependencies.

```sh
python3 -B Replay.py check
python3 -B Replay.py core
```

The first invocation verifies byte counts and SHA-256. The second runs the Python checks, compiles both C++17 programs with `c++ -O3` and repeats the census and the modular-symbol sums. Set CXX to the compiler executable if needed. The C++ computation may take several minutes. Its census is generated in temporary storage, then checked against the digest below. The modes `python` and `cpp` are also available separately.

To add Lean and SageMath use the following commands with their respective executables on PATH. The original run used Lean 4.36.0 with leanchecker, and SageMath 10.8 including eclib and PARI. For the `all` mode either run with Sage's Python or set SAGE_PYTHON to the corresponding absolute Python path with the Sage environment active.

```sh
python3 -B Replay.py lean
sage -python -B Replay.py sage
sage -python -B Replay.py all
```

The last mode compares every row of the two independently generated censuses and checks all other results. No remote data are fetched by the scripts. Use the original file bytes when checking the manifest.

## What is checked

- **Local46.py** checks the discriminant, c4, tangent cone and three small point counts for Cremona 46a2 (LMFDB 46.a1). It also computes the fixed points of negation to the relevant powers on a cyclic group of order five. The component-group and cohomology arguments are in the text.
- **Types.py** obtains invariant factors by row and column reduction. It compares all borders of one alternating block of each depth at the first three levels for 5 with the update formula. Further tests include mixed lengths, unit blocks and empty matrices. A separate enumeration checks the compression by running minima, including ties. These are finite calculations.
- **WalkStep.lean** proves the local two-coordinate construction over a commutative ring, an explicit bijection of a bordered kernel with a product once the allowed coordinates and a section are given, and preservation of each profile value by recording minima. The Lean file does not infer a Selmer structure, construct the section on the whole module or formalize a probability estimate. WalkStep.txt records the toolchain and the axioms reported in the original run.
- **Waiting.py** uses rational arithmetic. It checks visitation and renewal identities by propagating the unrestricted and stopped rank chains independently. It encloses the equilibrium unit probability, the limiting mean excess in steps, and the first positive zero of the meromorphic denominator beyond 1. The error bounds appear in the code and in the paper.
- **Census.cpp** sieves through 25,000,000. For the model [0, -1, 0, -149, 753] and each good prime q congruent to 1 modulo 5 it computes the point count m, checks the 5-primary cyclicity condition when relevant, and records the two rational points in a common cyclic quotient. For q at least 3,000 it seeks a point killed by just one integer in the Hasse interval. A baby-step giant-step search checks the whole interval. Direct counting is the fallback. To detect a noncyclic 5-Sylow subgroup it exhibits two 5-power points whose subgroups are not nested. To detect a cyclic one it uses a point of the full 5-power order, or the known group order with 5-adic valuation one.
- **CensusPARI.py** uses Sage and PARI for the sieve, point counts, group structure and point arithmetic. The TSV rows in increasing q are q, m, level, u, v. Level 0 means no admissible precision. The marker −1 denotes a noncyclic 5-Sylow subgroup. A positive level j is the largest admissible one capped at 4. Compute the multiples by m/5^j of P = (−13,18) and Q = (7,−2). Among the two images take one of larger order, choosing P on ties. If that order is h>1 give this generator coordinate 5^j/h and the other image the corresponding multiple. Both coordinates are zero for h=1. Reducing the row gives a representative at earlier levels. The census has 391,329 rows, 9,020,193 bytes with LF, SHA-256 `26d1defe826a95de07f410495e64a9e7aece140e13e6b0890fd619a5231f4c60`.
- **PrimeStats.py** counts singles and pairs by projective row, using binomial multiplicities on the diagonal. The valuation of the two-prime number is predicted by the point determinant. The further claim on the whole group is made only for pairs with a primitive row. The 21 previous checks modulo 25 come from the table for 2724a1 in the earlier paper. The first prime killing both points in the order-25 quotient was located in an exploratory search before fixing this census bound. The example is illustrative.
- **ThreePairs.cpp** evaluates the three sums modulo 125 directly. It uses both orders of the Euclidean algorithm, compares 46,875 integer cells and checks all 750 Hecke margins. The primes were selected by the predicted valuation, before summation. PrimeStats.py verifies the minimal partner for 251 in each class and the cumulative preliminary search count. The normalization is the stored Manin table divided by 2, using the least primitive root at each prime. The comparison with a Néron-period normalization is up to a common 5-adic unit.
- **Manin2724.txt**, **LineCheck.py** and **Regenerate.py** are the 2724 part of the [one-degree paper](https://doi.org/10.5281/zenodo.25245178), with the scripts restricted to that curve. ThreePairs.cpp adapts its PairTotals.cpp to precision 125. LineCheck verifies the projective line independently of the software normalization. The rational table was computed in both SageMath and eclib.

The companion text files are reference outputs, not inputs to the mathematical algorithms. The manifest covers every file except itself. The paper and the supplement are released under CC BY 4.0. Cited software and publications retain their own terms. AI systems contributed to the arguments, implementation and checks. Independent scholarly review is pending.
