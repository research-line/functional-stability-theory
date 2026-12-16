# Neutrale Anregungen auf Wilson-Gittern mit magnetischem Zentrumsfluss

Lukas Geiger · 16. Dezember 2026 · Preprint 0.1 · CC BY 4.0

Das Archiv in ein Verzeichnis entpacken und `python -B Verify.py` mit aktiven Assertions ausführen. Empfohlen sind Python 3.12 und die unveränderten LF-Zeilenenden. Es sind weder zusätzliche Pakete noch Datendownloads erforderlich.

Der Prüflauf kontrolliert die SHA-256-Werte und führt sieben Skripte aus. Die gesamte Standardausgabe wird mit Output.txt verglichen. Eine verletzte Assertion, ein Fehler des Unterprozesses oder eine Abweichung vom Referenztext beendet den Lauf. Die Tests verwenden ganze und rationale Zahlen. Sie prüfen endliche Beispiele zum Beweis. Eine Simulation des Wilson-Maßes findet nicht statt.

- Twist.py berechnet geordnete Quadrate in endlichen Untergruppen von SU(3) und SU(5). Eine Umkehrung der Plakettenkonvention bei unveränderter Translation führt zu Fehlern.
- Cycle.py zählt zyklische Belegungen bis auf gemeinsame Verschiebung. Der Test umfasst auch die triviale Verdrehung und Beispiele mit Divisionsrest. Er prüft außerdem die Ordnungen endlicher Impulsfolgen.
- Detour.py prüft die orientierten Produkte auf jedem Quadrat, den Streifenvergleich und die betroffenen Spalten auf drei kleinen zweidimensionalen Tori.
- Clipping.py verwendet rationale Schwellen und prüft die Stabilität an den Endpunkten sowie die Größe von Änderungen in dünn besetzten Reihen. Bei kurzen Reihen wird nur die Lipschitzschranke geprüft.
- Clusters.py verwendet dieselben Grundfunktionen. Es fasst die beiden Paare von Grenzspalten eines Streifens und die jeweils fünf Orte um einzelne Störungen vorab zusammen. Danach folgen die restlichen Vereinigungen, Entfernungen und Austausche. Die zwei Reihenfolgen können gleiche Tests enthalten. Gezählt werden Ausführungen.
- Fock.py vergleicht zwei symbolische Ableitungen. Der zweite Test schließt Exponentialwerte für eindimensionale Maße durch rationale Taylorabschätzungen ein.
- Measurements.py prüft die Wahrscheinlichkeiten und zentrierten Kovarianzformen für vier Alphabete auf ausgewählten Strahlen.

Kein Beweisschritt leitet eine allgemeine Ungleichung aus den Beispielen ab. Die untere Kopplungsschwelle im Artikel wird durch einen Existenzbeweis gesichert. Die kleinen endlichen Gruppen und Reihen in diesen Tests fallen nicht als zusätzliche Fälle unter den Spektralsatz. KI-Systeme haben bei der Entwicklung und Prüfung des Codes mitgewirkt.
