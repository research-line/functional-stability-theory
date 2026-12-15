# Computational supplement

**Selmer groups from unit-valued Kurihara numbers of one degree**
Lukas Geiger · 15 December 2026 · first preprint 0.1

The two examples use 5 and precision 25. The main example has nonzero 5-torsion in the Tate–Shafarevich group. The comparison curve has two rational points with independent reductions. Every number used for recovery is a unit. The nonunit at the empty index on the first curve is used separately to establish the minimal degree. The large effective cutoff is a theorem. The computations use short lists, with their own witnesses for the required scale.

## Reproduction

Unpack the complete archive. Run the following in the directory containing this file. Keep assertions enabled.

```sh
python3 -B Replay.py check
python3 -B Replay.py core
```

The first command checks SHA-256 and lengths. The second runs the Python checks and recomputes 36 pairs with a C++17 compiler. Python 3.10 or later suffices, with only the standard library. The compiler defaults to c++, and CXX can name another compiler executable. The modes python and cpp can also be used separately. The C++ run checks every integer cell by two orders of the Euclidean algorithm. This involves 852,167,500 unit arguments before folding by sign.

To verify the Lean file use Lean 4.36.0 with leanchecker on PATH and run `python3 -B Replay.py lean`. The two printed results concern uniqueness in a commutative ring with the specified units and radical condition, and independence of a quotient from the chosen lift. They do not formalize Galois cohomology, the main conjecture or the analytic prime bound.

The optional regeneration and prime-list check use SageMath 10.8. Set SAGE_PYTHON to the Python executable for that installation and put the corresponding tool directory on PATH. With an active Sage environment, run `python3 -B Replay.py sage`. The mode all combines all steps. Sage's display format may differ by version. The numeric checks compare the full tables byte for byte. The code creates temporary build products in a fresh directory, with no network calls.

## What to inspect

- Manin1246.txt and Manin2724.txt record each level, integer scale and row count, then the projective bottom row and the scaled plus period. LineCheck.py verifies the relations over the integers and proves a rank lower bound by elimination modulo 1009. It checks the period line without using a curve package.
- Reduction.py computes conductor and local data with PARI and Sage's generic algorithm. Regenerate.py compares eclib and Sage on every projective row, and writes the two tables. Local.py counts points independently, exhibits the cyclic 5-parts and computes the two rows for the rational points.
- PairTotals.cpp takes the Manin table, calculation mode 2, then the primes with their traces. It uses least positive primitive roots. The second line in each Pairs file lists prime and primitive root. Each subsequent row gives the two primes, the residue modulo 25 in the table normalization, the sum of all scaled symbol values and the scaled integer mixed moment. The last two columns precede division by the table scale. The table normalization is only needed up to a common 5-adic unit.
- Ratios.py reads the labelled pairs, lists all usable quartets in increasing order and checks the signed lifts. Failed observations stay in the data. A zero value of eta on an isolated quartet cannot distinguish zero from an undetected pairing.
- SwapRecovery.py implements the reconstruction for arbitrary labelled indices with the stated coverage. Give this routine a minimal reference set, a common list of additional labels and the complete dictionary of unit values on the indicated swaps on that list, keyed by sets of size n. It does not parse a sparse certificate. The optional exterior argument supplies unit witnesses of degree n+2. The exhaustive argument is a promise of coverage up to the theorem's cutoff. Do not set it merely because all subsets of a short list have been checked. The program tests 144 reconstructions on controlled alternating matrices and checks the 1246b1 quartet separately.
- OneTest.py constructs sparse certificates and verifies them separately using only a positive exterior label and the specified labelled unit observations. It tests the common first column construction, using the first two indices as a proposed pivot and requiring them to be separated by the second column even in the zero case. It also checks that a hidden change missed by every single and double swap is rejected by a triple. The tests use artificial matrices with arbitrary unit weights. The code assumes that the reference set is minimal, that the exterior label is certified and that the observations come from a consistent system.
- FirstPrimes.py independently scans the candidate primes through the stated endpoints in SageMath. It also accounts for the exclusion of 101.
- Selection.py is the optional historical screening check. It requires the three unmodified public Fisher text files named and pinned by SHA-256 inside that script, plus the SageMath Cremona database. In SageMath run `sage -python -B Selection.py DIRECTORY` and compare the output to Selection.txt. This separate provenance check is not a dependency of any proof, so the offline replay has no dependency on the external Fisher tables and does not run this step.
- Each companion text file reports the output of the corresponding script. OneDegree.txt records the Lean version and checks. SHA256.tsv covers every file except itself.

## Provenance and scope

The search used the two models labelled 1246b1 and 2724a1 in Cremona notation. The former came from Tom Fisher's [order-five data](https://www.dpmms.cam.ac.uk/~taf1000/g1data/order5.html). The latter came from [Cremona's tables](https://github.com/JohnCremona/ecdata) distributed with Sage. The proof uses the displayed equations and recomputed data. No rank or order label is an input to the verification. AI systems contributed to the proofs, implementation, checks and writing.

The article and this mathematical supplement are released under CC BY 4.0. External software and cited databases retain their own terms.
