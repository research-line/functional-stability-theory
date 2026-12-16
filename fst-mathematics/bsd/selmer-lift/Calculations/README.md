# Selmer groups from one cyclotomic series

Lukas Geiger · computational supplement · December 2026

[Deutsch](README_de.md)

## Three curves

Unpack the ZIP in an empty folder. Open **Transitions.html** in a browser. Choose English at the top. The diagram needs no network. Change the source exponent from one to three. At exponent two the second and third curves still agree. At three one map has trivial image and the other is onto. Moving the red light changes the cost of the same information. The last panel has two abstract examples of the same total length.

## Work with your own coefficients

Change to the folder containing Replay.py. The main program **Profiles.py** needs only standard Python. Use one valuation per coefficient of S^(d+2i), starting at i = 0. Here d is the order in S. Write None for a zero coefficient and omit trailing zeros. For a series, truncate only once the missing terms cannot affect the upper envelope through the chosen horizon. The input describes an ideal. It does not need a square unit at degree zero.

```python
from Profiles import Model, group
m = Model(0, [6, None, None, 0], 0, 3)
print(m.M)
print(list(m.spectrum(3, 2, [(3, 1, 0, 0)])))
print(m.least([(3, 1, 0, 0), (3, 2, 4, 4)]))
print(m.representatives(m.least(group(3, 2, [1, 1]))))
```

This uses G = p⁶ + S⁶, corank zero and horizon three. The four results are (0, 6, 6, 6), [0, 2], None and (2, 1). The upper envelope and the least compatible profile are indexed from zero. Sizes are base-p logarithms. A tuple (b, a, l, u) bounds the size of the image from exponent b to exponent a. Use None for an absent bound. For an exact group type use group(b, a, lengths), listing every positive length including repetitions. The method representatives removes the infinite columns and keeps one finite length per pair. Its input is a feasible whole profile. The solver addresses the abstract matrix problem. It cannot certify that an elliptic curve realizes a proposed profile.

Profiles.horizon(d, v, c) returns the least exponent that distinguishes every diagram for these coefficients and the specified corank. Zero means uniqueness without observations. None means there is no such finite level. Omit c for an unspecified corank. Supply the actual valuations at indices d and, for d = 0, two.

## Verification

Run with assertions enabled. Keep extra files outside the extracted folder. The SHA256.tsv manifest covers everything at its top level except itself. The text files next to programs are reference transcripts. The two Manin tables are mathematical inputs.

```
python -B Replay.py check
python -B Replay.py core
python -B Replay.py lean
python -B Replay.py sage
python -B Replay.py all
```

- **check** verifies the manifest. Each other command includes this check. **core** runs all standard Python tests and the independent interval calculation. The reference environment is Python 3.12.13 with python-flint 0.9.0. Use this version for matching interval printouts. **all** adds the Lean and Sage runs.
- **Exhaust.py** enumerates lists by the coefficient tails and compares the solver with the full sets. **Pencils.py** constructs exact polynomial matrices and checks their determinants at enough integers to certify the polynomial identities. It assumes the given p is an odd prime.
- **Points.py** verifies two point reductions on 2724a1. **LineCheck.py** verifies two integral projective symbol lines and computes cyclotomic sums. The tables and the elimination routine come from the [one-degree supplement](https://doi.org/10.5281/zenodo.25245178). The reduction routine is adapted from [the height supplement](https://doi.org/10.5281/zenodo.25254738).
- **Independent.py** enumerates prime traces directly. It bounds a Mellin integral for 2724a1 and encloses the real period and the twice-normalized symbols at three denominators for 321398d1. This is the longest task in core.
- **Lift.lean** proves the integer interpolation lemma and six other elementary claims using Std. Put Lean 4.36.0 and leanchecker on the search path. The replay compares the seven axiom reports and runs the separate checker. This is a partial formalization. It does not include Iwasawa theory or the realization theorem.
- **Explore.py** uses SageMath 10.8. Set SAGE_PYTHON to the executable of a Python environment with Sage. Include that environment's binaries on the search path. The script checks local data and recomputes two unsuccessful modular-symbol searches. Expect several minutes. Only Sage's advisory about the number of terms is removed from the comparison. The two searches are numerical evidence and are unnecessary for the proofs.

Released under CC BY 4.0. Cited work and third-party software retain their own terms. AI systems contributed to the arguments, code, checks and exposition. Independent scholarly review is pending.
