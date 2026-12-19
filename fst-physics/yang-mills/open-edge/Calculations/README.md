# Static sources at an open edge · supplementary checks

Lukas Geiger · 19 December 2026 · preprint 0.1

## Scope

The formal result YMKante19.bound proves the crossing implication used in Section VI. It assumes the scalar bounds on two continuous compressed energies and the sandwich for the two full levels. The operator estimates, Airy limit and application to SU(2) are proved in the paper. They have not been formalised here.

The Lean target and proof are exactly the sources checked with Lean 4.36.0 and Mathlib fc4f59e577feb1a4956671bc04ac18aaaf8cd842. A local kernel replay passed. The project file pins that revision to permit a separate rebuild. No local caches or machine-specific build records are included.

With Lean's elan and Lake installed, run in this directory

    lake update
    lake exe cache get
    lake build

The top-level module displays the theorem type and the axioms reported by Lean. The conventional axioms used are propext, Classical.choice and Quot.sound. The downloaded dependencies are separate from this archive.

## Independent finite checks

Use Python 3 with assertions enabled. The first script needs only the standard library. The second requires NumPy and SciPy.

    python Kasten.py
    python Airy.py

Kasten.py checks the geometry at 107 lengths, enumerates paths for d from 2 through 8 and checks rational coefficients. Airy.py separately enumerates 1630 detours and 2720 undirected flips for d from 2 through 16. It checks all path pairs by edge-set differences, then tests convergence of one-dimensional finite differences numerically. Its finite interval has right boundary near 20. The numerical output illustrates the continuum approximation for the endpoint coordinate. It does not certify the asymptotic remainder. The two text files are reference outputs, subject to floating-point rounding.

## Deutsch

Der Lean-Satz prüft die Schlussfolgerung zum Schnitt in Abschnitt VI unter den dort hergeleiteten Schranken. Die Operatorabschätzungen und der Airy-Grenzübergang sind schriftliche Beweise. Die beiden Python-Dateien prüfen die endliche Geometrie und die Zuordnung der Übergänge. Nur der letzte Spektraltest in Airy.py rechnet mit Gleitkommazahlen. Er illustriert den Grenzwert. Die Textdateien enthalten Vergleichsausgaben. Alle Anweisungen zur Reproduktion stehen oben. Für die Interpretation der Zahlen ist die Energieeinheit g²/2 zu beachten.
