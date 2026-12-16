# Die starke BSD-Formel für drei Spurkerne einer elliptischen Kurve vom Rang zwei

Lukas Geiger · 16. Dezember 2026 · Rechenbeilage · Preprint 0.1

Die drei Primzahlgrade sind 5, 7 und 11. Die zugehörigen Spurkerne über ℚ haben die Dimensionen 4, 6 und 10. Die Aussagen betreffen diese Varietäten. Die mathematischen Schlüsse von den Rechnungen zu den Selmergruppen und den führenden Termen stehen in den beiden Sprachfassungen der Arbeit.

## Nachrechnung

Alle Dateien in dasselbe Verzeichnis entpacken. Falls erforderlich, Python und python-flint in einer getrennten Umgebung installieren. Der dokumentierte Lauf verwendete Python 3.12.13 und python-flint 0.9.0. Weitere externe Python-Pakete werden nicht benötigt. Im entpackten Verzeichnis ausführen

    python -B Verify.py

Die Zusicherungen von Python müssen aktiviert bleiben. Der erfolgreiche Lauf endet mit „All seven checks passed.“ Zuerst werden die SHA-256-Prüfsummen kontrolliert. Das Protokoll liegt in Output.txt. Versionsangaben, Laufzeiten und letzte gedruckte Intervallstellen können variieren. Die Rechnung verwendet ganze Zahlen, endliche Ringe, rationale Arithmetik und nach außen gerundete Intervalle. Während der Prüfung wird weder das Netz aufgerufen noch eine vorab berechnete Klassengruppe oder eine Datenbank mit BSD-Werten benötigt.

## Dateien

| Skript | Aufgabe |
|---|---|
| Curve.py | Gleichung, Diskriminante, nicht zerfallende Knoten, Primzerlegung, Punktzahlen, drei Tests bei 47 und sechs Nachweise für die Erzeuger der Torsoren |
| Symbols.py | Projektive Paare, Symmetrie, Manin- und Hecke-Relationen, Rang 5471 modulo 1009, Charaktersummen und drei Determinanten |
| Calibrate.py | Periode, Fricke-Vorzeichen und strikt positive zweite Ableitung mit Restschranken |
| Units.py | Gleichungen der Gaußschen Perioden, Ganzheit, Normen und Unabhängigkeit der Einheiten mit Vorzeichen |
| Index.py | Kubische Artin-Koeffizienten, Gaußfaktoren, Residuum und strenger Regulatorvergleich |
| Dyadic.py | Zwei aufeinanderfolgende Quadratklassentests modulo 4 und Ränge nach Hinzunahme der globalen Spalten |
| Ternary.py | Hilfsmodul zum dyadischen Test für die elf Stellen über 3 |
| NormLocal.py | Spuren des formalen Logarithmus bis zum Grad p |

Candidates.json enthält drei Datensätze. Zu jeder Primzahl p gibt f die aufsteigenden Koeffizienten des Polynoms von θ an. Eine Einheit wird durch einen positiven Nenner d und anschließend die Koeffizienten zu θⁱbʲ dargestellt. Dabei durchläuft i zuerst die Werte 0 bis p−1, j die Werte 0 bis 2. Pair.json verwendet dieselbe Konvention bei 11 für ein Element der Absolutnorm neun. Die ganzen Zahlen können die exakte Reichweite eines JSON-Lesers mit Gleitkommazahlen erheblich übersteigen. Sie müssen als ganze Zahlen erhalten bleiben.

Manin2724.txt ist die unveränderte Spalte aus den Beilagen zu den Arbeiten [zu Kurihara-Zahlen eines Grades](https://doi.org/10.5281/zenodo.25245178) und [zu einer zyklotomischen Reihe](https://doi.org/10.5281/zenodo.25261913). Auf die Kopfzeile mit Niveau, Nenner und Zeilenzahl folgen projektive untere Zeilen und ein ganzzahliges Symbol. Symbols.py beruht auf LineCheck.py des Autors aus diesen Beilagen und prüft die Spalte erneut. Die Umrechnung in die reelle Periode wird im Text eigens begründet.

Die Klassenzahlrechnung beweist die Ungeradheit. Ob die Klassenzahl jeweils eins ist, bleibt offen. Eine vollständige Formalisierung der Beweise steht aus. KI-Systeme wirkten an Forschung und Ausarbeitung mit. Die Lizenz des Datensatzes gilt auch für diese Beilage.
