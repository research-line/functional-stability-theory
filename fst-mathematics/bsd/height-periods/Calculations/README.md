# The real period in elliptic regulators

Lukas Geiger · computational supplement to the first preprint · December 2026  
[Deutsch](README_de.md)

## A first test

Unpack the ZIP in an empty directory and change to that directory. Run with assertions enabled.

```
python -B Degree.py Example.json
python -B Replay.py core
python -B Replay.py all
```

The first command expands Ω(Y₁₁Y₂₂ − Y₁₂²). The coefficient of the square of the formal perturbation cancels. The row [0,1,2,1] records no power of τ, one power of Ω, degree two in Y and degree one along the generic symmetric rank-one line. The predicted least volume dimension is four in either case. Changing −1 to +1 in a copy of the input outside this folder gives degree two on the line. One Ω then fails the ordinary-period test.

## Scope of the test

Use one elliptic curve over the rationals, its real period for a rational differential and independent rational points modulo torsion. Y is the matrix of canonical height pairings for the origin, τ = 2πi. Theorem B assumes the period orbit bound (O) of OpenAI for the lower bounds and nonmembership assertions. Constructions giving upper bounds do not require (O). The scripts work with exact symbols. They cannot verify that the input comes from such points, confirm (O), or deduce a claim about a central L-value from a regulator. No numerical fitting is involved.

The JSON input is a list of terms [coefficient, a, b, pairs]. A term denotes the coefficient times τ raised to a, Ω raised to b and the product of the entries Yᵢⱼ indicated by the pairs [i,j]. Use integer exponents, a nonzero denominator for rational coefficients such as "1/2", integer coefficients without quotes and positive integer indices starting at one. Empty pairs give a constant in Y. Repeated pairs give powers. The entries Yᵢⱼ and Yⱼᵢ coincide. Grouping and cancellation come before the degree calculation. The empty sum has degree zero. Each output row [a,b,j,d] describes a nonzero homogeneous part of degree j in Y and line degree d. Output P denotes ordinary periods. P* allows inversion of τ. Wan is null outside P. CM denotes complex multiplication. The code reports both cases.

## Reproducing the checks

- **core** checks SHA256.tsv, all Python transcripts and the JSON example. Python 3.10 or later suffices, using only the standard library. The reference run used Python 3.12.13.
- **all** adds Lean 4.36.0 with Std and leanchecker on the search path. The smaller choices check, python and lean run the manifest, the Python part and the Lean part respectively. Each includes the manifest. Extra regular files at the top level make that check fail. Run without optimization.
- **RankOne.py** compares exact ranks of coefficient conditions with Weyl dimensions and, in smaller cases, spans of products of minors. No prime is used as a substitute for rational rank.
- **Degree.py** checks determinants through size six and 1,056 individual allocations of powers in the two cases. Without arguments it reproduces Degree.txt. Expansion costs grow rapidly with the number of factors.
- **Curves.py** checks small rational and finite-field calculations on the three curves and 224 pairs of bordered determinant and adjugate identities, including singular matrices.
- **Height.lean** verifies six elementary identities and implications. There is no Lean formalization of the period theorem or of this preprint. The reference output records the axioms and the separate kernel check. The replay compares the axiom lists and runs leanchecker anew.

The manifest covers all members except itself. The text files record reference output. They are used for comparison, never as input to the mathematical algorithms. The paper and supplement are released under CC BY 4.0. Cited work and third-party software retain their own terms. AI systems contributed to the arguments, code, tests and presentation. Independent scholarly review is pending.
