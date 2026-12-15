# The real period in elliptic regulators

Lukas Geiger · [Preprint 0.1](https://doi.org/10.5281/zenodo.25254738) · 15 December 2026 · [All versions](https://doi.org/10.5281/zenodo.25254737)

[English paper](HeightPeriods_en.pdf) · [Deutscher Artikel](HeightPeriods_ger.pdf) · [Archive](Height_checks.zip) · [How to run the checks](Calculations/README.md)

## Why a determinant saves a coordinate

Take independent rational points on an elliptic curve over the rational numbers. Write Y for their canonical height matrix and Ω for the least positive real period of a rational invariant differential. Replace the symbolic symmetric matrix X by X + Tzzᵗ with a variable vector z. In two dimensions the term quadratic in T cancels in the determinant.

| Polynomial in the entries of Y | Degree on the line | First ordinary period along powers of Ω | Volume dimension |
|---|---:|---|---:|
| Product of two diagonal entries | 2 | Ω² Y₁₁Y₂₂ | 5 |
| Two-point regulator | 1 | Ω det Y | 4 |
| Regulator of r points | 1 | Ω det Y | r + 2 |

The constructions are unconditional. Minimality and the classification in Theorem B assume the period orbit bound (O) in §8 of the paper. This is [Theorem 7.3 of a recent preprint](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/paper.pdf) outside the [companion Lean checks](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md). The approximation result in §17 has its own extra input. No proof of the general Birch and Swinnerton-Dyer conjecture is claimed.

Bei analytischem Rang eins gilt über Gross–Zagier die obere Schranke drei für die zentrale Ableitung, unter (O) auch die untere Schranke. Über ℚ(i) zeigt ein unbedingtes Gegenbeispiel, warum die Annahme rationaler Punkte für den elliptischen Satz wichtig ist. [Deutsche Anleitung](Calculations/README_de.md)

## Exact calculation

Run these commands from the Calculations directory with Python 3.10 or later.

~~~sh
python -B Degree.py Example.json
python -B Replay.py core
~~~

The example gives a volume dimension of four in the conditional table. In a copy outside the package, replace −1 by +1. The quadratic term then survives. The second command compares the saved outputs with fresh exact calculations. The alternative `all` includes the six elementary checks in Lean 4.36.0 and leanchecker.

[SHA256.tsv](SHA256.tsv) covers both PDFs, both TeX files, the archive and its 13 files. It excludes itself and this page. The two line breaks after the author lines in the archived instructions are intentional Markdown hard breaks.
