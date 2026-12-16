# Selmer groups from one cyclotomic series

[English paper](SelmerLift_en.pdf) · [Deutsche Fassung](SelmerLift_ger.pdf) · [Preprint 0.1](https://doi.org/10.5281/zenodo.25261913) · [All versions](https://doi.org/10.5281/zenodo.25261912)

An elliptic curve can have classes at level 5 that lift to level 25 but have no lift to level 125. This paper asks what can be learned about such transitions from the coefficients of one cyclotomic series.

## Three curves at the prime five

Each entry counts the classes at level 5 which can be reached from the indicated level. The identity is included.

| Curve | From 5 | From 25 | From 125 | Rational rank | Analytic rank |
|---|---:|---:|---:|---:|---:|
| 1246b1 | 25 | 1 | 1 | 0 | 0 |
| 321398d1 | 25 | 25 | 1 | 0 | 0 |
| 2724a1 | 25 | 25 | 25 | 2 | 2 |

The last two curves have isomorphic diagrams of groups and maps through level 25. Localization data and labelled generators are omitted. For 2724a1 the proof of the analytic rank uses a separate sign estimate for a modular integral.

For the application to curves, Section 1 assumes a prime of good ordinary reduction at least five, full residual image and explicit local conditions. In a class of integral matrices the paper constructs all admissible profiles and computes exact ranges of image sizes. For curves these give bounds. The realization of all profiles by elliptic curves and the general Birch and Swinnerton-Dyer conjecture remain open.

## Reproduce the work

Download [Lift_checks.zip](Lift_checks.zip) and extract it, or use the [unpacked files](Calculations/). Open [Transitions.html](Calculations/Transitions.html) from disk to compare the curves offline. The English and German instructions give the required versions and the scope of each check.

- [Instructions](Calculations/README.md) · [Anleitung](Calculations/README_de.md)
- [File hashes](SHA256.tsv) · [Archive contents](Calculations/SHA256.tsv)
- [Seven elementary Lean statements](Calculations/Lift.lean) · [Calculation log](Calculations/Lift.txt)

From the extracted directory, run `python -B Replay.py core` for the main numerical checks. The `all` option also runs SageMath, Lean and the independent checker. The matrix construction and the Iwasawa-theoretic arguments use mathematical proofs in the paper.

## Deutsch

Bei 321398d1 und 2724a1 stimmen die betrachteten Gruppen und Abbildungen bis zur Stufe 25 überein. Aus der Stufe 125 erreicht bei der ersten Kurve nur die Nullklasse die Stufe 5. Bei der zweiten erreichen sie alle 25 Klassen. Die rationalen und analytischen Ränge werden für jede Kurve getrennt nachgewiesen.

Unter den arithmetischen Annahmen in §1 liefert die Reihe Schranken für die Selmergruppen. Für Matrizen mit dem angegebenen Determinantenideal und der verlangten Symmetrie sind diese Schranken scharf. Die arithmetische Umkehrung und die allgemeine BSD-Vermutung bleiben offen. Zur Nachrechnung das [Archiv](Lift_checks.zip) entpacken und [die Anleitung](Calculations/README_de.md) öffnen.
