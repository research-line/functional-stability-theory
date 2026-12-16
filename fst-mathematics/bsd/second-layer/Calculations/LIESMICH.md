# Zwei Spurkerne in der zweiten Stufe eines zyklotomischen Turms

Lukas Geiger · Rechenbeilage · Preprint 0.1

Die Rechnungen betreffen die Kurve 2724a1 und die Erweiterung vom Grad 25 im 125. Kreisteilungskörper. Ein erfolgreicher Lauf prüft die endlichen Rechnungen. Die Arbeit erläutert, wie die arithmetischen, analytischen und kohomologischen Argumente ihre Ergebnisse verwenden.

## Nachrechnung

Das vollständige Archiv entpacken. Der Referenzlauf verwendete Python 3.12.13 mit python-flint 0.9.0, einen C++17-Compiler (clang++), Unterstützung für ganzzahlige Zwischenwerte mit 128 Bit, die Standardbibliothek für C++-Threads und eine 64-Bit-Plattform. Der Compiler muss die in Totals.py verwendeten Optionen unterstützen. Bei Bedarf kann die Umgebungsvariable CXX auf das ausführbare Programm ohne weitere Argumente gesetzt werden. Die Abhängigkeiten gesondert installieren. Im entpackten Verzeichnis ausführen

    python -B Verify.py

Die Zusicherungen von Python müssen aktiviert bleiben. Die ursprüngliche Kodierung der Dateien und die Zeilenenden beibehalten. Verify.py überprüft die Prüfsummen in SHA256SUMS, startet die zehn Rechnungen und vergleicht die Ausgabe mit Output.txt. Bei Übereinstimmung endet das Protokoll mit „Output matches the reference.“ Der Rückgabewert 2 nach allen zehn Tests bedeutet, dass das Protokoll abweicht. In diesem Fall zuerst die Versionen und die letzten Stellen der Intervalle vergleichen. Totals.py übersetzt die beiden C++-Dateien in temporären Verzeichnissen und kann mehrere Minuten benötigen. Die Prüfung läuft ohne Datenbank und ohne Netzverbindung.

## Rechnungen

| Programm | Prüfung |
|---|---|
| Units.py | Einheitengitter der ersten Stufe, Vorzeichen und Ränge in Restklassenkörpern |
| Exact.py | Zwei Relativnormen, Konjugierte und die neuen Quadratklassen bei 251 und 2251 |
| Bit.py | Binärarithmetik im Restklassenkörper vom Grad 100 |
| Dyadic.py | Bilder der Einheiten und Punkte bei 2, Ränge und Konjugation |
| Symbols.py | Projektive Manin-Relationen, Hecke-Gleichungen und frühere Normen |
| Calibrate.py | Normierung der reellen Periode und eine zweite Ableitung mittels Intervallarithmetik |
| Local.py | Zerlegung in den Hilfskörpern und Punktzahlen über endlichen Körpern |
| Totals.py | Zwei Summationsverfahren, Resultante, größter gemeinsamer Teiler und Divisionsrest |
| Moment.py | Erste Ableitung modulo dem außergewöhnlichen quadratischen Faktor und fünf direkte Prüfungen |
| Compare.py | Vergleich eines Einheitenregulators mit dem Produkt aus Klassenzahl und Regulator |

Measure.cpp verwendet die gewöhnliche euklidische Division. Second.cpp rechnet mit betragskleinsten Resten beider Vorzeichen. Beide Programme berechnen die vollständigen Zeilen U, T0 und T1 getrennt aus derselben Manin-Tabelle. Die Rechnungen für T0 und T1 umfassen nach Paarung der Vorzeichen jeweils 115.912.400 Eingaben. Die beiden Klassen im ersten zyklotomischen Quotienten entsprechen 1 und 1+q modulo q² nach Herausdividieren der Teichmüller-Untergruppe. Die unterschiedlichen Reste beschränken den Grad des ausgezeichneten Faktors. Aus diesen beiden Koeffizienten allein ergibt sich sein genauer Wert noch nicht. Die Skripte rechnen mit ganzen Zahlen, endlichen Ringen, rationalen Zahlen und nach außen gerundeten Intervallen. Das Indexargument für die Einheiten beweist eine Gleichheit zweier ganzer Zahlen. Ihr gemeinsamer Wert kann größer als eins sein.

Moment.cpp berechnet den ersten Koeffizienten gesondert und bestimmt den Grad zu eins. Die exakte ganzzahlige Transformation verwendet 1374 Tabellen in Gruppen von höchstens 138, vier Threads und rund 2,5 GiB Arbeitsspeicher. Auch dieser Schritt kann mehrere Minuten dauern. Bei den fünf kleinen Primzahlen werden alle 25 Einträge mit direkten Summen verglichen. Der große Lauf kontrolliert Hecke-Summen und vier Einträge der Transformation in jeder Tabelle. Laufzeitangaben des kompilierten Programms bleiben außerhalb des Vergleichsprotokolls.

## Daten

First.json enthält die Einheiten der ersten Stufe. Die Koeffizienten des Körperpolynoms stehen in aufsteigender Reihenfolge. Jede Einheit beginnt mit einem Nenner. Dann folgen die Koordinaten für Produkte von Potenzen des Erzeugers vom Grad fünf und des kubischen Erzeugers. Der erste Exponent wechselt am schnellsten. Die drei Zeilen von Vector.json gehören zu 1, b und u der kubischen Ganzheitsbasis. In jeder Zeile folgen auf die Konstante vier aufeinanderfolgende Perioden der Stufe 25 und zwanzig der Stufe 125. Beide Folgen beginnen in Exact.py mit Index null. Alle Einträge ganzzahlig lesen. Gleitkommazahlen können die großen Koeffizienten unbemerkt verändern.

Manin2724.txt beginnt mit Niveau, Nenner und Zeilenzahl. Danach folgen projektive untere Zeilen und je ein ganzzahliges Symbol. Die Tabelle, Symbols.py und Calibrate.py stimmen bytegenau mit der [ersten Rechenbeilage zu den Spurkernen](https://doi.org/10.5281/zenodo.25278390) überein. Units.py wurde an den einzelnen Datensatz aus jener Beilage angepasst. Die Skripte prüfen die Eingaben erneut. KI-Systeme haben die Forschung und die Ausarbeitung unterstützt. Für diese Dateien gilt die Lizenz des Eintrags.
