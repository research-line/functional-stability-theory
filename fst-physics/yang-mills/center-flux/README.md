# Center twists and electric flux on isotropic Wilson lattices

[English paper](CenterFlux_en.pdf) · [Deutsche Fassung](CenterFlux_ger.pdf) · [Preprint 0.1](https://doi.org/10.5281/zenodo.25267381) · [All versions](https://doi.org/10.5281/zenodo.25267380)

How much energy does a unit of electric flux cost if it winds around a short circle? What changes if it winds around a growing circle instead? The paper studies both questions for a single Wilson transfer operator, including the cases of SU(2) and SU(3).

| Quantity | Geometry | Conclusion |
|---|---|---|
| Cost of a center twist | One short circle, sufficiently large common Wilson coefficient and the time window of Theorem 1 | Upper and lower bounds of area order at fixed coupling and short length |
| Pure short-flux energy | Spatial sizes in Theorem 2 | Exponentially small upper bound |
| Change in sector energy | Any positive fixed coupling, a change in one charge | At most a constant times the length in that direction |
| Energy per unit length | A nontrivial charge along a growing circle, with the orthogonal section fixed | A positive finite limit independent of the remaining charges |

The bounds apply at fixed lattice spacing. The energy of a winding sector does not establish a local neutral gap. The four-dimensional continuum Yang–Mills mass gap remains open here. The [earlier correction to version 2.7](../README.md) stands.

## Reproduce the finite checks

[Download the archive](CenterFlux_checks.zip) and follow [the instructions](Calculations/README.md) in the extracted directory. The five programs use exact arithmetic and deterministic finite checks. The coordinate test for the twist uses a finite cyclic group and only tests the placement of seams. The two TeX sources and the archive contents are listed alongside the PDFs in [SHA256.tsv](SHA256.tsv). The manuscript describes the role of AI systems. Independent scholarly review is pending.

## Deutsch

Bei einer reinen Flussladung auf dem kurzen Kreis kann die Energie im angegebenen Größenbereich exponentiell klein werden. Für eine nichttriviale Ladung auf einem wachsenden Kreis hat die Energie pro Länge bei festem Querschnitt einen positiven Grenzwert. Die Resultate betreffen Windungen auf dem Gitter. Für die lokale neutrale Masselücke im vierdimensionalen Kontinuum fehlt weiterhin ein Beweis.

Die [fünf Rechenbeispiele](Calculations/LIESMICH.md) lassen sich aus dem [Archiv](CenterFlux_checks.zip) ohne Netzverbindung nachrechnen, sobald die benötigten Pakete installiert sind.

Lukas Geiger · 16 December 2026 · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
