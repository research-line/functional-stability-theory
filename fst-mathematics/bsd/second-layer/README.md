# Two trace kernels in the second layer of a cyclotomic tower

[English preprint](SecondLayer_en.pdf) · [Deutsche Fassung](SecondLayer_ger.pdf) · [Zenodo v0.1](https://doi.org/10.5281/zenodo.25301655) · [All versions](https://doi.org/10.5281/zenodo.25301654)

## Results

Let E be the rank-two curve 2724a1. The cyclic field K of degree 25 in the 125th cyclotomic field contains a quintic subfield. Taking the trace to the quintic field or to the rationals yields two abelian varieties over the rationals. For q = 2,318,249, the preprint gives the following formulas.

| Target of the trace | Dimension | Group of rational points | Tate–Shafarevich group | L(1) divided by real volume |
|---|---:|---|---|---:|
| Quintic field | 20 | Trivial | (ℤ/(5q)ℤ)² | 134,356,960,650,025 |
| Rationals | 24 | Trivial | (ℤ/(25q)ℤ)² | 3,358,924,016,250,625 |

The dual point groups are trivial and the Tamagawa products are one. In the cyclotomic layer of degree qⁿ, each q-primary group is a pair of cyclic groups of order qⁿ⁺¹. Only the q-part of the strong formula is asserted in positive layers.

[The previous work](../trace-kernels/) treats the first layer and the prime 5 in this tower. The present paper combines a descent in degree 75 with an exact modular-symbol calculation. The dichotomy in Theorems A and B and the first moment in Proposition 3 are independent of the last comparison. Theorem C uses Theorem 101 and Proposition 84 of [Wan](https://doi.org/10.1017/fms.2015.16), including the use of weight-one interpolation in the proof of that proposition. Sections 47–56 describe the restriction and the comparison of degrees.

For E itself Corollary 4 is relative. Finiteness of its Tate–Shafarevich group over the rationals, its absolute strong formula and the general Birch and Swinnerton-Dyer conjecture remain outside the conclusion. The preprint describes the use of AI. Independent scholarly review is pending.

## Reproduction

- Run pdfLaTeX twice on the [English](SecondLayer_en.tex) or [German](SecondLayer_ger.tex) source.
- Extract the [computational supplement](SecondLayer_checks.zip) or use [Calculations](Calculations/README.md). Run `python -B Verify.py` from its directory with assertions enabled. The reference environment uses Python 3.12.13, python-flint 0.9.0 and a C++17 compiler supporting 128-bit integer intermediates. There are ten checks and a [reference transcript](Calculations/Output.txt).
- The [SHA-256 manifest](SHA256.tsv) covers both PDFs, the TeX files, the archive and all 21 extracted files.
- Six short [package tests](../../../tests/test_bsd_second_layer.py) check release integrity, scope, displayed equations and selected arithmetic identities. They do not execute the large sums or establish the external theorems.

The preprint and its supplement are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
