# BSD Positivity Normal Form

Public reproducibility package for the BSD domain supplement in the Functional Stability Theory program.

Zenodo concept DOI: <https://doi.org/10.5281/zenodo.19087443>

## Status

This folder contains the public v1.5 paper files released on Zenodo (Record <https://doi.org/10.5281/zenodo.21610295> and <https://doi.org/10.5281/zenodo.21610292>). Version 1.5 incorporates the 3-page frontmatter architecture, Chicago/APA title casing, author-pair en-dash typography, comprehensive RevTeX 4-2 table hardening (Tables 1–8), and the 4-tier TikZ vector architecture schema (`fig:bsd_architecture`) visualizing the positivity normal-form structure. In strict compliance with research governance (§ 79 and § 80), all mathematical statements, proofs, theorems, and epistemic boundaries remain unchanged: rank <= 1 is verified through the Gross-Zagier/Kolyvagin regime, while the rank >= 2 Higher Gross-Zagier bridge remains open.

## Files

| File | Purpose | Pages |
|------|---------|-------|
| `BSD_Positivity_EN.tex` / `BSD_Positivity_EN.pdf` | English paper source and PDF | 29 |
| `BSD_Positivity_DE.tex` / `BSD_Positivity_DE.pdf` | German paper source and PDF | 31 |
| `BSD_Positivity_kombi.pdf` | Combined bilingual EN+DE PDF with interactive bookmarks | 60 |
| `../../scripts/bsd/compute_bsd_verification.py` | BSD formula sanity checks for selected LMFDB curves | - |
| `../../scripts/bsd/compute_height_saturation.py` | Rank-1 identity and quadratic-twist heuristic plot | - |
| `../../scripts/bsd/compute_rank2_lmfdb.py` | Rank-2 regulator positivity sample and plot | - |
| `../../scripts/bsd/compute_height_saturation.png` | Generated plot from the height-saturation script | - |
| `../../scripts/bsd/compute_rank2_lmfdb.png` | Generated plot from the rank-2 regulator script | - |

## Reproduce

From the repository root:

```bash
PYTHONIOENCODING=utf-8 python scripts/bsd/compute_bsd_verification.py
PYTHONIOENCODING=utf-8 python scripts/bsd/compute_height_saturation.py
PYTHONIOENCODING=utf-8 python scripts/bsd/compute_rank2_lmfdb.py
```

The plot scripts write their PNG outputs next to the scripts in `scripts/bsd/`.

## Publication Gate

Internal proof notes, review chains, planning files, and Zenodo credentials are intentionally not part of this public package. They remain local-only until the project reaches the required completion gate.

## Related work · Weitere Arbeit

The separate paper [Selmer groups from unit-valued Kurihara numbers of one degree](one-degree/) studies finite-level recovery under the hypotheses in §1. [Version 0.1](https://doi.org/10.5281/zenodo.25245178) includes both language editions and calculations for 1246b1 and 2724a1.

Die eigenständige [Arbeit zu Selmergruppen](one-degree/OneDegree_ger.pdf) rekonstruiert unter den Voraussetzungen in §1 die Gruppe auf einer festen Primzahlpotenzstufe. Die allgemeine BSD-Vermutung bleibt offen.

The [paper on random indices](selmer-walk/) asks how long it takes to find the first unit before a minimal index is known. Its [first version](https://doi.org/10.5281/zenodo.25250497) proves a weighted search bound and a distribution law at fixed curve under the extended Riemann hypothesis for Dedekind zeta functions.

Die [Arbeit zu zufälligen Indizes](selmer-walk/SelmerWalk_ger.pdf) untersucht, wie die Gruppe beim Wechsel örtlicher Bedingungen wächst oder schrumpft. §5 präzisiert die lokale Eingabe bei schlechten Primzahlen, die auch in der Arbeit über einen einzigen Grad verwendet wird.

The [regulator paper](height-periods/) studies the real period multiplying the regulator on the arithmetic side of BSD. The [first version](https://doi.org/10.5281/zenodo.25254738) gives unconditional constructions and a classification conditional on a period orbit bound. Section 15 explains the additional input that connects this question to a central derivative of analytic rank one.

Die [Arbeit zu den Regulatoren](height-periods/HeightPeriods_ger.pdf) unterscheidet den bekannten Periodennachweis, die Konstruktion eines Volumens und die bedingte exakte Dimension. Der allgemeine Vergleich mit dem Leitkoeffizienten ab Rang zwei bleibt offen.

The [paper on Selmer groups and lifts](selmer-lift/) uses one cyclotomic series. Its [first version](https://doi.org/10.5281/zenodo.25261913) classifies the compatible matrix profiles. For three curves it computes the images at level 5 from every higher level.

Die [Arbeit zu den Selmergruppen](selmer-lift/SelmerLift_ger.pdf) erklärt, weshalb selbst gleiche Gruppen und Übergänge bis 25 noch verschiedene Ränge zulassen. Der Vergleich aus Stufe 125 trennt zwei der Kurven. Die Umkehrung der Schranken ist für die untersuchte Matrizenklasse bewiesen.
