# Wechselnde Beweisbaumzahlen bei der Approximation durch DNNFs

Lukas Geiger · 16. Dezember 2026 · Preprint 0.1 · CC BY 4.0

Entpacke das Archiv in einen Ordner und führe den folgenden Befehl mit Python 3.12 aus. Es werden keine Zusatzpakete, Datenabrufe, Netzwerkzugriffe oder Installationsschritte benötigt. Zusicherungen müssen aktiv sein. Die Proben verwenden ganze Zahlen und exakte Brüche. Die größte Gangprobe zählt 191.102.976 Tupel auf und bündelt jeweils 48 Testeingaben in einer ganzen Zahl.

```text
python -B Verify.py
```

Das Prüfprogramm kontrolliert SHA-256-Prüfsummen und vergleicht die vollständige Standardausgabe der vierzehn Skripte mit Output.txt. Bei einer falschen Zusicherung, einem Fehler eines Unterprozesses oder einer Abweichung von der Referenzausgabe stoppt der Lauf. Die Dateien werden unverändert mit LF-Zeilenenden benötigt.

## Geprüfte Aussagen

- Walks.py vergleicht einfache Tupel und die Schichtschaltung, prüft den Fehler doppelter Markierungen und testet kleine Übergangsmatrizen durch bruchfreie Elimination.
- Selection.py prüft gemeinsame Schichtwahlen, das induzierte Matching und die Rechnung über zwei Kanten bei Verdopplung der Gruppen.
- Certificates.py zählt entfaltete Bäume und prüft Produkttabellen vor und nach Projektion.
- Clipping.py prüft binäre Endstrecken, Vorzeichenmittel, rationales Abschneiden und verschobene Diagonalmasken.
- Switches.py vergleicht gierige und optimale Wechselfolgen, prüft Vorzeichen und testet ein Produkt mit zu vielen Faktoren.
- Degree.py prüft die Behälterüberdeckung und numerische Ungleichungen mit rationaler Arithmetik. Die Datei enthält auch Tests für zwei frühere Parameterwahlen.
- Field.py prüft Polarisierung, Paarung und dreidimensionale Interpolation an einer ergänzenden Spaltenfamilie. Es verwendet eine Erweiterung E vom Grad drei über dem Körper mit acht Elementen und anschließend eine quadratische Erweiterung. Die Spalten sind b(1 + aω + a²ω²)(1 + AT) mit a,b im Körper von acht Elementen, ω vom Grad drei und A in E. Das ist eine eigene kleine Probe der Identitäten.
- Rational.py verwendet die Kehrwertspalten der Arbeit und vergleicht die beiden Körperprodukte.
- Additive.py vergleicht die additiven Transformationen mit direkter Auswertung und Schulmultiplikation, einschließlich der Konstanten aus der Aufzählung der Rekursionswege.
- Intervals.py prüft gewichtete Listen, unvollendete Restintervalle und das abstrakte Beispiel zu vorzeichenbehafteten Momenten.
- Separation.py prüft die übersprungenen Streifen und die Schichtberechnung mit Knotenkopien.
- Powers.py prüft die angehobenen Potenzsummen, die Walsh-Rechnung mit zwei Zeilen und die Interpolation aus den Abschnitten 37 bis 41. Es prüft die skalierten ganzzahligen Identitäten auch vor dem Auslesen der Parität. Mehrere große ganzzahlige Produkte sind nötig. Die Ziffernbreiten richten sich bei den verkleinerten Fällen nach den tatsächlichen Koeffizientenschranken.
- Affine.py prüft die Walsh-Koeffizienten zu allen Exponenten auf drei Bits in der Sechs-Bit-Konstruktion, die Richtungsableitungen und die Wirkung affiner Störungen auf gemischte Differenzen.
- Margin.py prüft die Einschließungen der verschobenen Tschebyscheff-Faktoren. Das Programm grenzt die jeweils größte Nullstelle durch rationale Intervallhalbierung ein und rundet bei dyadischen Rechnungen nach außen. Es prüft Vorzeichen oberhalb der Schwelle und beide Gradparitäten.

Die endlichen Prüfungen beweisen keine asymptotischen Aussagen. Eine allgemeine Trennung von Komplexitätsklassen wird nicht beansprucht.

https://creativecommons.org/licenses/by/4.0/
