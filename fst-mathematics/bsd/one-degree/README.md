# Selmer groups from unit-valued Kurihara numbers of one degree

Lukas Geiger · [Preprint 0.1](https://doi.org/10.5281/zenodo.25245178) · 15 December 2026 · [All versions](https://doi.org/10.5281/zenodo.25245177)

[English paper](OneDegree_en.pdf) · [Deutscher Artikel](OneDegree_ger.pdf) · [Archive](Degree_checks.zip) · [Reproduction guide](Calculations/README.md)

## Two curves with the same residual dimension

Both curves have 5-Selmer dimension two. The examples in §17 recover different groups at precision 25.

| Curve | 25-Selmer group | Rank | 5-primary Tate–Shafarevich group |
|---|---|---:|---|
| 1246b1 | (ℤ/5)² | 0 | (ℤ/5)² |
| 2724a1 | (ℤ/25)² | 2 | 0 |

For 1246b1 the first four primes give a zero error term. Replace 4651 by 18451 and the six unit values give 20 modulo 25. Only the second test detects the inner entry. For 2724a1 two independent point rows explain why zero is the correct answer.

The general result reconstructs a prime-power Selmer group under the reduction, Galois and local hypotheses in §1. Once a minimal unit index is known, the input consists of labelled unit residues in a single degree. The extended Riemann hypothesis for Dedekind zeta functions enters the explicit prime bounds. Neither example requires those bounds. The general Birch and Swinnerton-Dyer conjecture remains open.

## Was die Rechnungen zeigen

Bei beiden Kurven ist die Dimension der 5-Selmergruppe zwei. Auf 1246b1 erkennt erst das zweite Primzahlquartett den hier gesuchten Anteil. Das erste liefert einen ergebnislosen Nullbefund. Bei 2724a1 entscheiden zwei unabhängige Punktzeilen die Rangfrage.

Unter den Voraussetzungen in §1 genügen nach Wahl eines minimalen Einheitenindexes die beschrifteten Einheitenwerte eines Grades zur Rekonstruktion. Die erweiterte Riemannsche Vermutung wird für die expliziten Primzahlschranken verwendet. Die allgemeine BSD-Vermutung bleibt offen. Der frühere [Artikel zur Positivität](../README.md) hat ein eigenes Zenodo-Konzept.

## Run the checks · Nachrechnung

Run from this directory with Python 3.10 or later and assertions enabled.

~~~sh
cd Calculations
python -B Replay.py check
python -B Replay.py python
~~~

[Instructions](Calculations/README.md) cover the C++17 recomputation, two Lean lemmas and optional SageMath regeneration. The historical selection uses external tables and can be replayed separately. [SHA256.tsv](SHA256.tsv) covers both PDFs, the TeX sources, the archive and all 28 entries. It excludes itself and this page.

Die beiden Lean-Beweise betreffen algebraische Teilschritte. Die arithmetischen und analytischen Beweise stehen in den Artikeln. Die Auswahl der Kurven ist in §18 und in [Selection.py](Calculations/Selection.py) dokumentiert.
