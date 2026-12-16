# Sechs Fermat-Kurven vom Grad 68

Begleitdateien zu Lukas Geiger, *Die rationale Hodge-Vermutung für Fermat-Varietäten vom Grad 68. Ein Beweis mit sechs Kurven*, erster Preprint, Dezember 2026. CC BY 4.0.

## Rechnung wiederholen

Alle Dateien in dasselbe Verzeichnis entpacken. Dort mit Python ab Version 3.10 ausführen

    python -B Verify.py

Das Prüfprogramm kontrolliert die neun in SHA256SUMS verzeichneten Dateien, führt alle drei Rechnungen aus und vergleicht die Ausgaben mit den archivierten Texten. Es gleicht nur die Zeilenenden CRLF und LF an. Bei Erfolg steht am Ende „Family68: exact output matches“. Die Zusicherungen von Python müssen aktiv sein. Die Standardbibliothek genügt. Die Prüfung arbeitet offline.

## Aussage der Rechnungen

- Verify68.py prüft beide Listen, die Altersgleichung für jede Einheit, die Markierungen und alle zehn Zeilentypen auf beiden Seiten von Tabelle 1. Die Zwischentabellen aus sieben Zeilen mit Gesamtgrad 44 haben einen gemeinsamen Teiler 2. Für die zusammenhängenden Überlagerungen im Text verwenden wir die vollständigen Tabellen. Die Determinanten für die Gitterbasis und die Vergleichsliste sind 1 und 2.
- Maps68.py übernimmt die Tabelleneinträge und bildet Polynome modulo 65537. Geprüft werden Grade, Quadratfreiheit, getrennte Nullstellenmengen und die beiden Wertetripel in Konstruktionsreihenfolge. Die erste markierte Urbildstelle bei 0 wird vor der weiteren Verwendung des übrigen Polynoms abgespalten. Die erzeugten Polynome behalten ihren Leitkoeffizienten. Der Text beschreibt die Anhebung über die rationalen Zahlen.
- Family68.py differenziert die Auswertung über dualen Zahlen modulo 65537. Das Skript berechnet alle drei Spalten einzeln einschließlich der Ableitung bei Polynomdivision durch s−λ. Die Matrizen gelten vor Rücknahme der Zielpermutationen. Die Determinanten sind 10819 und 47282.
- Die drei TXT-Dateien enthalten die vollständigen Sollausgaben. Alle drei Rechnungen lassen sich auch einzeln mit demselben Interpreter starten.

Die Rechnungen betreffen die endliche Arithmetik. Die Argumente zur Überdeckung, zu den Korrespondenzen, zur Erzeugung des Gitters und die externen Voraussetzungen des gewichteten Korollars stehen im Text. Die konkreten rationalen Abbildungen sind Beispiele. Die Variation der drei Parameter liefert einen zweiten Dominanzbeweis für die Auswertung auf der Basis.
