# Integral Hodge lattices of products of CM elliptic curves

Lukas Geiger · Supplement to preprint 0.1 · 15 December 2026

The paper proves arithmetic and geometric statements for specified products. The examples below check the algorithms on finite inputs. They cannot establish a theorem about all conductors.

## Reproducing the results

Use Python 3.10 or later. Run inside this directory, in an environment you control, with assertions enabled and without Python optimization. No network access is required. Each command verifies SHA-256 digests and byte lengths before comparing the complete computed JSON values with the supplied outputs. The scripts use UTF-8 and LF. Extract the archive without changing line endings.

```text
python -B Replay.py check
python -B Replay.py basic
python -B Replay.py ambient
python -B Replay.py sage
```

- **check** uses only the standard library. The manifest covers every file in this directory except itself.
- **basic** also uses only the standard library. We used CPython 3.12.13.
- **ambient** uses a Python environment with `python-flint==0.9.0`.
- **sage** uses the Python interpreter of a SageMath installation with `sage.all` importable. We used the Python interpreter in a SageMath 10.8 environment. It may be different from the one used for the other checks.

The original six programs can also be run separately. Each writes JSON to standard output. For `Smithfaktoren.py` take the final line, after the progress messages. No computed file is needed as input to its own calculation.

| Program | Independent input or operation | Comparison |
|---|---|---|
| PairProducts.py | Tensor products of pair classes on standard lattices | 98 indices, full invariant factors, and the separate example without CM |
| IdealPairs.py | Period ideals and their principal counterparts | 20 indexed tests at three discriminants |
| AmbientLattices.py | Saturated integer kernel, Hermite and Smith normal forms | All 118 lists and both choices on eight slots, D = −20 |
| Smithfaktoren.py | Weighted elimination on balanced words | 118 lists and 1,161 of the local profiles below checked with a second choice of partners |
| ConductorTests.py | Suffix criterion, boundary rule and projector denominator | 3,076 local profiles including 193 boundary cases |
| PathNorms.py | Exact rational elimination with two partner choices | 700 paths and 110 cuts through ten slots |

`control.json` collects D, conductor list f and the Smith list from the 98 and 20 profiles. `ideal_indices.json` retains the latter period indices in the same order. Smith entries in the smaller tables can be decimal strings. Read them as exact integers. The entry `noncm` in `PairProducts.json` concerns the four index-three sublattices in the example of lelong_ridge, [paper 136 v2](https://rstation.ai/problems/hodge_conjecture/papers/136/v2). The obstruction concerns products of divisor classes.

Local test values D = −p^e encode the valuation at p only. They need not be quadratic field discriminants. With valuations doubled in the implementation, the shift from the different can be odd. At 2, the allowed values of e are 0, 2 and 3. A preliminary enumeration that also allowed e = 1 is excluded. In the first boundary run one profile occurred twice. The released test uses step sizes 2 and 3 at eight slots and p = 2 to avoid this overlap and checks uniqueness of every parameter tuple.

## Nachrechnung auf Deutsch

Die vier Befehle oben prüfen zunächst die Dateien anhand von Länge und SHA-256. Der erste prüft nur das Paket. Für `basic` genügt die Python-Standardbibliothek. Für `ambient` wird python-flint 0.9.0 und für `sage` der Python-Interpreter einer SageMath-Installation benötigt. Wir haben mit Python 3.12.13 beziehungsweise SageMath 10.8 gearbeitet. In der jeweils passenden Umgebung im entpackten Verzeichnis ausführen. Die Zusicherungen in Python müssen aktiv bleiben.

Die beiden SageMath-Skripte erzeugen aus den Paaren die vollständigen 98 und 20 Listen. Die kleine Vergleichstabelle und die Liste der Idealindizes folgen der Reihenfolge dieser Ausgaben. Die unabhängige Rechnung im umgebenden Gitter konstruiert den gesättigten ganzzahligen Kern. Sie prüft zusätzlich sämtliche 70 Faktoren bei D = −20 auf acht Plätzen für zwei Wahlen von Periodenidealen. Der fehlende Faktor drei im Beispiel ohne CM betrifft ausschließlich die Erzeugung durch Divisoren.

Bei 1.161 der 3.076 lokalen Profile vergleichen wir auch zwei Partnerwahlen. In einem ersten Grenzlauf gab es eine Doppelung. Bei acht Plätzen und p = 2 nutzen die Zusatztests deshalb die Schrittweiten 2 und 3. Das Programm prüft, dass alle Parametersätze verschieden sind. Die weiteren Programme prüfen die Führerbedingung, die erste Korrektur, den Projektornenner und die Normformel. In den lokalen Rechnungen bezeichnet D = −p^e allein die vorgegebene Bewertung. Der erste Versuch ließ an der Primzahl 2 auch e = 1 zu. Diese Möglichkeit entfällt für Fundamentaldiskriminanten. Die endlichen Rechnungen prüfen die Umsetzung der Formeln. Die Beweise im Artikel sind davon unabhängig.

## Attribution

© 2026 Lukas Geiger. The original code and data in this supplement accompany the preprint under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Python, SageMath and python-flint are separate dependencies and are not distributed here. AI tools contributed to code, calculations, text and checking. The paper describes their role.
