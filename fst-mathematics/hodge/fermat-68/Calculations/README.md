# Six Fermat curves at degree 68

These files accompany Lukas Geiger, *The rational Hodge conjecture for Fermat varieties of degree 68 via six curves*, first preprint, December 2026. CC BY 4.0.

## Reproduce the arithmetic

Extract all files into the same directory. With standard Python 3.10 or later, from that directory run

    python -B Verify.py

The driver checks the nine files listed in SHA256SUMS, runs all three calculations and compares their output to the archived text, allowing only CRLF/LF conversion. A successful run ends with “Family68: exact output matches”. Use the normal interpreter with assertions enabled. No packages, network access or optimization solver are required.

## Read the evidence

- Verify68.py checks the two lists, the age equation at every unit, the marked slots and all ten row types on both sides of Table 1. It also checks the seven-row intermediate tables. The degree-44 subtotals have a common divisor 2. Use the full tables for the connected covering curves in the paper. The integral basis and the contrast with the standard tuple give determinants 1 and 2.
- Maps68.py imports the table entries and constructs polynomials modulo 65537. It verifies all degrees, squarefreeness, disjoint supports and the two evaluation triples in construction order. The first marked preimage at 0 is separated before the other marked polynomial is used. Generated polynomials keep their leading coefficients. The inputs have rational lifts as explained in the paper.
- Family68.py differentiates the evaluations over dual numbers modulo 65537. It computes the three columns separately, including the derivative of polynomial division by the factor s−λ. Read the matrices before undoing the target permutations. The determinants are 10819 and 47282.
- The three TXT files contain the full expected output. You can also run each calculation directly using the same interpreter.

The arithmetic checks do not certify a Hodge-theoretic implication. The covering argument, correspondences, integral spanning argument and dependence of the weighted corollary on prior work are in the text. Each fixed rational map is an example. Varying the three parameters gives another proof of dominance for the evaluation on the base.
