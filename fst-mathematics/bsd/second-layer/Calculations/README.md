# Two trace kernels in the second layer of a cyclotomic tower

Lukas Geiger · computational supplement · preprint 0.1

The calculations concern the curve 2724a1 and the extension of degree 25 in the 125th cyclotomic field. A successful run checks the finite computations. The paper explains how the arithmetic, analytic and cohomological arguments use their outputs.

## Reproduction

Unpack the complete archive. The reference run used Python 3.12.13 with python-flint 0.9.0, a C++17 compiler (clang++), support for 128-bit intermediate integers, the standard C++ thread library and a 64-bit platform. The compiler must support the flags used in Totals.py. When necessary, set the environment variable CXX to a compiler executable without extra arguments. Install dependencies separately. From this directory run

    python -B Verify.py

Use a normal Python interpreter with assertions enabled. Keep the sources and data in their original byte encoding and line endings. Verify.py verifies the input digests in SHA256SUMS, runs the ten calculations, and compares their output to Output.txt. A match ends with “Output matches the reference.” Exit code 2 after all ten tests means that the transcript differs. Compare version numbers and final interval digits before drawing a conclusion. Totals.py compiles into temporary directories and can take several minutes. No database or network connection is needed during the tests.

## Calculation guide

| Program | Check |
|---|---|
| Units.py | Unit lattice in the first layer, signatures and residue ranks |
| Exact.py | Two relative norms, conjugates and the new square classes at 251 and 2251 |
| Bit.py | Binary arithmetic in the residue field of degree 100 |
| Dyadic.py | Unit and point images at 2, ranks and conjugation |
| Symbols.py | Projective Manin relations, Hecke equations and previous norms |
| Calibrate.py | Real-period normalization and a second derivative by interval arithmetic |
| Local.py | Splitting in the auxiliary fields and finite-field point counts |
| Totals.py | Two summation methods, resultant, polynomial gcd and remainder |
| Moment.py | First derivative modulo the exceptional quadratic and five direct checks |
| Compare.py | Interval comparison of a unit regulator with the class number times the regulator |

Measure.cpp uses ordinary Euclidean division. Second.cpp uses signed nearest remainders. Each method computes the full rows U, T0 and T1 separately from the same Manin table. Each of T0 and T1 covers 115,912,400 inputs after pairing signs. The two classes in the first cyclotomic quotient are 1 and 1+q modulo q², after quotienting by the Teichmüller subgroup. The distinct remainders bound the degree of the distinguished factor. These two coefficients alone do not determine the degree. The scripts use exact integers, finite rings, rational arithmetic and outward enclosures. The unit index argument yields an equality of two integers. It need not make either one equal to one.

Moment.cpp computes the first coefficient separately and fixes the degree at one. Its exact integer transform uses 1374 tables in batches of at most 138, four threads and about 2.5 GiB of working memory. Allow several minutes for this step as well. The five small-prime runs compare all 25 entries with direct sums. The large run checks Hecke sums and four transform entries in every table. The timing information from the compiler program is excluded from the transcript.

## Data

First.json contains the degree-five unit record. The field polynomial uses increasing powers. Each unit starts with a denominator followed by coordinates for powers of the degree-five generator times powers of the cubic generator, with the first exponent varying fastest. The three rows of Vector.json multiply 1, b and u of the cubic integral basis. Within a row the coordinates multiply 1, four consecutive periods of level 25 and twenty consecutive periods of level 125, starting at index zero in Exact.py. Keep all entries as integers. Floating-point JSON readers can silently change them.

Manin2724.txt contains the level, the denominator and the number of rows, followed by projective bottom rows and an integer symbol. The table, Symbols.py and Calibrate.py agree byte for byte with the [first trace-kernel supplement](https://doi.org/10.5281/zenodo.25278390). Units.py is adapted to the single record from that supplement. The scripts recheck the inputs. AI systems assisted with research and preparation. The record license applies to these files.
