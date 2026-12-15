# Integral Hodge lattices of products of CM elliptic curves

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25227104.svg)](https://doi.org/10.5281/zenodo.25227104)

Lukas Geiger · [Preprint 0.1](https://doi.org/10.5281/zenodo.25227105) · 15 December 2026 · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

[English paper](HodgeLattices_v01_en.pdf) · [Deutsche Fassung](HodgeLattices_v01_ger.pdf) · [TeX EN](HodgeLattices_v01_en.tex) · [TeX DE](HodgeLattices_v01_ger.tex) · [CM_checks.zip](CM_checks.zip)

## What the paper proves

Every integral Hodge class on a product of complex elliptic curves with complex multiplication is an integral sum of products of divisor classes. The conductors and CM fields may vary. The paper determines precisely when path weights give all Smith exponents of the pairing. It gives the first correction at the prime boundary and treats the effect of isogenies separately. The general Hodge conjecture remains open.

## Was das Paper beweist

Auf einem Produkt komplexer elliptischer Kurven mit komplexer Multiplikation ist jede ganzzahlige Hodge-Klasse eine ganzzahlige Summe von Produkten von Divisorklassen. Führer und CM-Körper dürfen variieren. Das Paper bestimmt genau, wann die Pfadgewichte sämtliche Smith-Exponenten der Paarung liefern. Es gibt die erste Korrektur an der Primzahlschwelle an und untersucht den Einfluss von Isogenien gesondert. Die allgemeine Hodge-Vermutung bleibt offen.

## Checks · Nachrechnung

From this directory, check the supplement and replay its standard-library calculations with Python 3.10 or later. Run with assertions enabled.

~~~text
cd Calculations
python -B Replay.py check
python -B Replay.py basic
~~~

[Detailed instructions · Ausführliche Anleitung](Calculations/README.md) include the additional python-flint and SageMath runs. The numerical examples test the algorithms. Die endlichen Rechnungen prüfen die Algorithmen. Die Beweise stehen in den Artikeln.

[SHA-256 and byte lengths · Prüfsummen und Dateigrößen](SHA256.tsv) cover the papers, sources, archive and unpacked files. The manifest excludes itself and this navigation page.

Version 0.1 · [10.5281/zenodo.25227105](https://doi.org/10.5281/zenodo.25227105)

All versions · Alle Fassungen · [10.5281/zenodo.25227104](https://doi.org/10.5281/zenodo.25227104)
