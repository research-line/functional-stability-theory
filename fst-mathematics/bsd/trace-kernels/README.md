# Strong BSD for three trace kernels

[English preprint](TraceBSD_en.pdf) · [Deutsche Fassung](TraceBSD_ger.pdf) · [Zenodo 0.1](https://doi.org/10.5281/zenodo.25278390) · [All versions](https://doi.org/10.5281/zenodo.25278389)

## What is proved

Take the rank-two curve E with equation y² = x³ − x² − 149x + 753. For p = 5, 7 and 11, let K be the cyclic field of degree p and conductor p². Its trace kernel A arises from the map from the Weil restriction to E. Theorem A verifies the strong Birch and Swinnerton-Dyer formula for A over the rationals. The classes in its Tate–Shafarevich group come from everywhere locally soluble trace equations.

| p | dim A | rank A | order of Ш(A) | product of Tamagawa numbers | L(A,1) / Ω(A) |
|---:|---:|---:|---:|---:|---:|
| 5 | 4 | 0 | 25 | 1 | 25 |
| 7 | 6 | 0 | 49 | 1 | 49 |
| 11 | 10 | 0 | 121 | 1024 | 123904 |

Theorem B gives a relative result for E. Theorem C determines the p-primary group and verifies the p-part of the formula for each interval in the corresponding tower. In Theorem D, intermediate fields distinguish products whose numerical invariants over the rationals agree. The absolute strong formula for E and the general rank conjecture remain open here. Independent scholarly review is pending.

## Verification

The [supplement](Trace_checks.zip) is the same archive as on Zenodo. Its [unpacked files](Calculations/README.md) include all inputs and the reference transcript. The recorded run used Python 3.12.13 and python-flint 0.9.0. In an environment with these installed, run the following command in this directory with assertions enabled.

```sh
python -B Calculations/Verify.py
```

[SHA256.tsv](SHA256.tsv) covers both TeX files, both PDFs, the archive and all sixteen members. The seven computations verify finite inputs. The mathematical arguments and the use of AI assistance are described in both language editions.

## Ergebnis und Grenzen

Die starke BSD-Formel wird für drei abelsche Varietäten vom Rang null verifiziert. Sie sind über den rationalen Zahlen einfach und zerfallen über K in Potenzen der elliptischen Ausgangskurve. Zwei Spurgleichungen liefern Erzeuger der jeweiligen Tate–Schafarewitsch-Gruppe.

Bei der elliptischen Kurve vom Rang zwei bleibt die absolute Formel offen. Die Arbeit zeigt dort die Gleichheit der normierten führenden Terme vor und nach der ersten Erweiterung. Über allen Stufen der drei Türme wird die Primärgruppe am jeweiligen Turmprimort bestimmt. Die [deutsche Anleitung](Calculations/LIESMICH.md) beschreibt die Rechnungen und ihre Grenzen.

Lukas Geiger · 16 December 2026 · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
