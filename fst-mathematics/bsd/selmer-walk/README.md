# Kurihara numbers at random indices

Lukas Geiger · [Preprint 0.1](https://doi.org/10.5281/zenodo.25250497) · 15 December 2026 · [All versions](https://doi.org/10.5281/zenodo.25250496)

[English paper](SelmerWalk_en.pdf) · [Deutscher Artikel](SelmerWalk_ger.pdf) · [Archive](Walk_checks.zip) · [Reproduction guide](Calculations/README.md)

## Three groups behind a single zero

On the curve 2724a1 the initial 25-Selmer group is (ℤ/25)². Changing one local condition gives the following examples from §17.

| Prime | Modified group | Kurihara number modulo 25 |
|---:|---|---:|
| 251 | ℤ/25 | 0 |
| 1801 | ℤ/25 ⊕ (ℤ/5)² | 0 |
| 16 932 701 | (ℤ/25)³ | 0 |

For a fixed curve and prime satisfying §1, the paper gives a limiting law for these modified groups when the number of auxiliary primes tends to infinity. A separate weighted search uses fewer than n + 0.65 primes in expectation to reach the first unit, without knowing the residual Selmer dimension n in advance. Both results use the extended Riemann hypothesis for Dedekind zeta functions. The reconstruction then builds on [the one-degree method](../one-degree/). Each query counts a whole modular-symbol sum. There is no comparable running-time claim.

Die Gewichtsregel und die gleichverteilte Stichprobe beantworten verschiedene Fragen. Beide betreffen eine feste elliptische Kurve. Für 46a2 zeigt §5, warum die geometrische Komponentengruppe auch bei rationaler Tamagawa-Zahl eins wichtig sein kann. Die benötigte Folgerung für unverzweigte Erweiterungen von p-Potenzgrad bleibt bestehen. Die allgemeine BSD-Vermutung bleibt offen.

## Reproduce the checks

From the Calculations directory run the following command with Python 3.10 or later.

~~~sh
python -B Replay.py python
~~~

[Instructions](Calculations/README.md) cover the full C++17, SageMath, PARI and Lean run. Two programs agree on the coordinates for 391,329 good primes congruent to 1 modulo 5. The pair counts in Table 1 are deductions from point coordinates. The three pairs in Table 2 are checked by direct summation in two orders. The repository test also enumerates all 15,625 alternating four-by-four matrices modulo five.

[SHA256.tsv](SHA256.tsv) covers both PDFs, the TeX sources, the archive and all 22 entries. It excludes itself and this page. The three Lean checks address elementary parts of the update and the compression of the list of valuations. The arithmetic and probability proofs are written arguments.
