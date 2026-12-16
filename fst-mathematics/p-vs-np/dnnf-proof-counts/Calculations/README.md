# Alternating proof counts in DNNF approximation

Lukas Geiger · 16 December 2026 · preprint 0.1 · CC BY 4.0

Extract the archive into one directory and run the following command with Python 3.12. No external packages, data downloads, network access or installation step are required. Leave assertions on. The checks use exact integers and fractions. The largest walk check enumerates 191,102,976 tuples with 48 test inputs packed into each integer.

```text
python -B Verify.py
```

The runner checks SHA-256 digests and compares the complete standard output of the fourteen scripts to Output.txt. A failed assertion, a subprocess error or a change in the reference output stops the run. Use the unmodified files with LF line endings.

## What is checked

- Walks.py compares simple tuples and the layered circuit, checks the error from duplicate labels and tests small transition matrices by fraction-free elimination.
- Selection.py checks common layer assignments, the induced matching and the two-edge box calculation.
- Certificates.py counts unfolded trees and checks product tables before and after projection.
- Clipping.py checks binary suffix decompositions, sign averages, rational clipping and shifted diagonal masks.
- Switches.py compares greedy and optimal alternating sequences, checks signs and tests a product with too many factors.
- Degree.py checks bin coverage estimates and numerical inequalities with rational arithmetic. It also retains checks for two preliminary parameter choices.
- Field.py checks the polarization, pairing and three-coordinate interpolation on an auxiliary column family. It uses a degree-three extension E of the field with eight elements and then a quadratic extension. Its columns are b(1 + aω + a²ω²)(1 + AT), with a,b in the field of eight elements, ω of degree three and A in E. This is a separate small test of the identities.
- Rational.py uses the reciprocal columns from the paper and compares the two field products.
- Additive.py compares the additive transforms to direct evaluation and schoolbook multiplication, including the constants obtained by enumerating recurrence paths.
- Intervals.py checks weighted lists, unfinished tails and the abstract signed moment example.
- Separation.py checks the skipped strips and the layered computation with copies of vertices.
- Powers.py checks the lifted power sums, the two-row Walsh computations and the interpolation in Sections 37 to 41. It also checks the scaled integer identities before extracting parity. Several large integer products are required. The digit widths for the reduced instances use the actual coefficient bounds.
- Affine.py checks the Walsh coefficients for all three-bit exponents in the six-bit construction, their derivatives and the effect of affine perturbations on mixed differences.
- Margin.py checks enclosures for the shifted Chebyshev factors. The program brackets each largest root by rational bisection and rounds dyadic operations outwards. It checks signs beyond the threshold and both choices of degree parity.

The finite checks do not prove the asymptotic statements. No general complexity separation is claimed.

https://creativecommons.org/licenses/by/4.0/
