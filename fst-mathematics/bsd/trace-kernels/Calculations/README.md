# Strong BSD for three trace kernels of a rank-two elliptic curve

Lukas Geiger · 16 December 2026 · computational supplement · preprint 0.1

The three prime degrees are 5, 7 and 11. The corresponding trace kernels over Q have dimensions 4, 6 and 10. The results are specific to those varieties. The proof of the statements that relate the computations to Selmer groups and leading terms is in the two language editions of the paper.

## Reproduction

Unpack all files into one directory. Install Python and python-flint in an isolated environment if necessary. The recorded run used Python 3.12.13 and python-flint 0.9.0. No other external Python package is needed. From the unpacked directory run

    python -B Verify.py

Keep Python assertions enabled. Successful execution ends with the line “All seven checks passed.” The program verifies SHA-256 digests before running the calculations. The included transcript is Output.txt. Version numbers, run times and the last printed interval digits can vary. The checks use exact integers, finite rings, rational arithmetic and outward enclosures. There is no network activity or reliance on a remotely supplied class group or a database of BSD quantities during the run.

## Files

| Script | Purpose |
|---|---|
| Curve.py | Equation, discriminant, nonsplit nodes, prime splitting, point counts, three tests at 47 and six witnesses for the torsor generators |
| Symbols.py | Projective pairs, symmetry, Manin and Hecke relations, rank 5471 modulo 1009, character sums and three determinants |
| Calibrate.py | Period, Fricke sign and a strictly positive second derivative with explicit tails |
| Units.py | Equations for the Gaussian periods, integrality, norms and independence of the units with the sign |
| Index.py | Cubic Artin coefficients, Gauss factors, the residue and a rigorous regulator comparison |
| Dyadic.py | Two successive square class tests modulo 4 and ranks after adding global columns |
| Ternary.py | Auxiliary module used by Dyadic.py for the eleven places over 3 |
| NormLocal.py | Traces of the formal logarithm through degree p |

Candidates.json is a list of three records. For each prime p, f lists the ascending coefficients of the polynomial of θ. A unit is encoded by a positive denominator d followed by the coefficients in the order θⁱbʲ with i varying fastest, 0 ≤ i < p and 0 ≤ j < 3. Pair.json uses the same convention at 11 for one element of absolute norm nine. These integers can be much larger than the exact range of a floating-point JSON parser. Preserve them as integers.

Manin2724.txt is the original column from the supplements to [the one-degree paper](https://doi.org/10.5281/zenodo.25245178) and [the cyclotomic-series paper](https://doi.org/10.5281/zenodo.25261913). It uses the header “level denominator row-count”, followed by projective bottom rows and an integer symbol. Symbols.py adapts the author's LineCheck.py from those supplements and verifies the column anew. The conversion to the real period is proved separately in the paper.

The class group calculation proves that the class number is odd. It does not assert that the class number is one. Testing the scripts is distinct from a formal verification of the full arguments. AI systems assisted with the research and preparation. The license of the record applies to this supplement.
