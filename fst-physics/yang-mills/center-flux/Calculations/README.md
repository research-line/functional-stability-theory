# Center twists and electric flux on isotropic Wilson lattices

Lukas Geiger · 16 December 2026 · Preprint 0.1 · [ORCID](https://orcid.org/0009-0005-7296-1534) · [Deutsch](LIESMICH.md)

These exact finite checks accompany the arguments in the paper. They do not measure a continuum mass gap. The proofs do not use the test outputs as assumptions.

## Reproduce the checks

Use a fresh Python 3.12 environment. The reference run used CPython 3.12 and python-flint 0.9.0. Only Gram and Axes need python-flint. Keep the files together, including Layers for the import by Corners. From the extracted directory run

```sh
python -m pip install python-flint==0.9.0
python -B Verify.py
```

The verifier checks SHA-256 for the 13 files listed in SHA256SUMS and runs the five programs without writing bytecode. It compares all standard output with the .txt files, normalizing Windows line endings in the output. Preserve the archive's original file bytes when extracting or copying. Each individual program can also be run with Python and no arguments. Optimized Python is deliberately rejected because it disables assertions.

## What is compared

| Program | Exact comparison | Expected result |
|---|---|---|
| Gram | Direct determinant after removing a tree and one anchor vs the one-form spectral product in Lemma 3 | 50 matches, including 289/288 for one scalar sign twist |
| Quaternions | Oriented face multiplication through order two vs the curvature differential and the quadratic coefficient | 3,096 faces |
| Layers | Occupied components and layer translations on 4 × 4 and five larger periodic geometries | 65,536 binary assignments and 1,500 three-color assignments |
| Corners | Isolated defects, straight walls and small patches on three further geometries | 116 calls. The single-defect series gives 48 distinct mismatches with a certified common majority. Six recur in the patch tests |
| Axes | Exchange of the projected direction with time using Fourier blocks of a finite cyclic gauge model | 36 pairs, including the zero-coupling control |

The trees and quaternion inputs use fixed pseudorandom seeds. The count of assignments is a count of test inputs. Some inputs repeat. It is not a Wilson probability. The stronger finite-size statement with two well-defined majorities uses the additional aspect condition in the paper.

## The axis exchange

For a periodic two-dimensional slice with 2n sites the two straight cycles and the boundaries of all but one square give a basis of divergence-free flows over the field of three elements. The adjacent-face differences determine the boundary coefficients up to a common constant. Windings fix the two remaining coefficients. Fixing both charges leaves 3^(2n−1) labels. The basis uses separate forward links even on a circle of size two.

The plaquette coefficient of the trivial character is a, the other two coefficients are b. The common denominator (a+2b)^(6nu) is omitted on both sides. A temporal seam in a second direction weights the trace by its character. On exchange of axes this seam becomes a spatial weight on every slice. Summing the three lifts of each face-label difference, with their phases on the distinguished square, implements that weight. A pair of integer matrices holds the coefficients of 1 and a primitive cube root of unity. Cyclicity of trace permits all spatial weight on one side of the temporal convolution.

For each of (a,b) = (3,1) and (5,4), omitting the second twist changes all twelve comparisons. Keeping it temporal changes the six with unequal sides. With (1,0) only the neutral sector survives. The output uses integer charge labels modulo three. Label 0 is trivial, label 1 is nontrivial. This finite group and these tiny circumferences are outside the hypotheses of the main theorems. They test placement of the second twist. The integrated trace alone cannot distinguish conjugate characters.

## Provenance

AI systems assisted with mathematical development, coding, writing and checks. The accompanying preprint describes scope and limits. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
