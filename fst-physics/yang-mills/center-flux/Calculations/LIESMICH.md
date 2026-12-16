# Zentrumsverdrehungen und elektrischer Fluss auf isotropen Wilson-Gittern

Lukas Geiger · 16. Dezember 2026 · Preprint 0.1 · [ORCID](https://orcid.org/0009-0005-7296-1534) · [English](README.md)

Die exakten endlichen Kontrollen begleiten die Beweise im Artikel. Sie messen keine Masselücke im Kontinuum. Die Beweise verwenden die Testausgaben an keiner Stelle als Voraussetzung.

## Rechnungen wiederholen

Eine neue Umgebung mit Python 3.12 genügt. Die Referenzrechnung verwendete CPython 3.12 und python-flint 0.9.0. Nur Gram und Axes benötigen python-flint. Alle Dateien gehören in dasselbe Verzeichnis, da Corners das Modul Layers importiert. Im entpackten Verzeichnis ausführen

```sh
python -m pip install python-flint==0.9.0
python -B Verify.py
```

Das Prüfprogramm kontrolliert die SHA-256-Werte der 13 Dateien aus SHA256SUMS und startet fünf Programme ohne Speicherung von Bytecode. Es vergleicht die vollständigen Ausgaben mit den Textdateien und vereinheitlicht dabei Windows-Zeilenenden in der Ausgabe. Beim Entpacken und Kopieren müssen die Dateibytes des Archivs erhalten bleiben. Die Programme lassen sich auch einzeln mit Python ohne Argumente starten. Sie lehnen den optimierten Python-Modus ab, weil er die Zusicherungen abschaltet.

## Was wird verglichen?

| Programm | Exakter Vergleich | Erwartetes Ergebnis |
|---|---|---|
| Gram | Direkte Determinante nach Entfernung von Baum und Anker mit dem Spektralprodukt aus Lemma 3 | 50 Übereinstimmungen, darunter 289/288 für eine skalare Vorzeichenverdrehung |
| Quaternions | Orientierte Flächenprodukte bis zur zweiten Ordnung mit dem Krümmungsdifferential und dem quadratischen Koeffizienten | 3.096 Flächen |
| Layers | Besetzte Komponenten und Schichtverschiebungen auf 4 × 4 und fünf größeren periodischen Gittern | 65.536 binäre und 1.500 dreifarbige Belegungen |
| Corners | Isolierte Defekte, gerade Trennwände und kleine Flecken auf drei weiteren Gittern | 116 Aufrufe. Die Einzeldefektserie liefert 48 verschiedene Abweichungen bei gesicherter gemeinsamer Mehrheit. Sechs davon treten in den Fleckentests erneut auf |
| Axes | Tausch der projizierten Richtung mit der Zeit über Fourier-Blöcke eines endlichen zyklischen Eichmodells | 36 Paare einschließlich der Kontrolle bei Kopplung null |

Die Auswahl der Bäume und der Quaternioneneingaben benutzt feste Startwerte der Zufallsgeneratoren. Die Zahl der Belegungen zählt Testeingaben. Einzelne Eingaben wiederholen sich. Aus den Anzahlen folgen keine Wahrscheinlichkeiten unter dem Wilson-Maß. Für die stärkere endliche Aussage mit zwei gesicherten Mehrheiten gilt die zusätzliche Bedingung an das Seitenverhältnis im Artikel.

## Der Achsentausch

Bei einem periodischen zweidimensionalen Schnitt mit 2n Plätzen bilden die beiden geraden Umläufe zusammen mit den Rändern aller bis auf ein Quadrat eine Basis der divergenzfreien Flüsse über dem Körper mit drei Elementen. Differenzen benachbarter Flächen bestimmen die Randkoeffizienten bis auf eine gemeinsame Konstante. Die beiden übrigen Koeffizienten ergeben sich aus den Windungen. Sind beide Ladungen fest, bleiben 3^(2n−1) Markierungen. Auch bei Umfang zwei zählt jede Vorwärtskante einzeln.

Der Plaquettenkoeffizient des trivialen Charakters ist a, die beiden anderen sind b. Der gemeinsame Nenner (a+2b)^(6nu) entfällt auf beiden Seiten. Eine zeitliche Naht in einer zweiten Richtung gewichtet die Spur mit dem zugehörigen Charakter. Nach dem Tausch der Achsen wird diese Naht auf jedem Schnitt zu einem räumlichen Gewicht. Dazu werden die drei Hebungen der Differenz der Flächenmarkierungen mit ihren Phasen auf dem ausgezeichneten Quadrat summiert. Ein Paar ganzzahliger Matrizen speichert die Koeffizienten von 1 und einer primitiven dritten Einheitswurzel. Wegen der Zyklizität der Spur kann das ganze Raumgewicht auf einer Seite der zeitlichen Faltung stehen.

Für (a,b) = (3,1) und (5,4) ändert das Weglassen der zweiten Verdrehung jeweils alle zwölf Vergleiche. Bleibt die Verdrehung zeitlich, ändern sich jeweils die sechs mit ungleichen Seiten. Für (1,0) überlebt nur der neutrale Sektor. Die Ausgabe verwendet Ladungsmarkierungen modulo drei. Die Markierung 0 ist trivial und 1 ist nichttrivial. Die endliche Gruppe und die kleinen Umfänge liegen außerhalb der Voraussetzungen der Hauptsätze. Sie prüfen die Lage der zweiten Verdrehung. Die integrierte Spur allein trennt konjugierte Charaktere nicht.

## Herkunft

KI-Systeme halfen bei mathematischer Entwicklung, Programmierung, Text und Prüfungen. Der zugehörige Preprint beschreibt die Reichweite der Ergebnisse. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
