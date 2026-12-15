# Die reelle Periode im elliptischen Regulator

Lukas Geiger · Rechenanhang zum ersten Preprint · Dezember 2026  
[English](README.md)

## Ein erster Test

Das ZIP in einen leeren Ordner entpacken und in diesen Ordner wechseln. Die Zusicherungen in Python müssen eingeschaltet bleiben.

```
python -B Degree.py Example.json
python -B Replay.py core
python -B Replay.py all
```

Der erste Befehl entwickelt Ω(Y₁₁Y₂₂ − Y₁₂²). Der quadratische Term der formalen Störung fällt weg. Die Zeile [0,1,2,1] bedeutet keine Potenz von τ, eine Potenz von Ω, Grad zwei in Y und Grad eins auf der generischen symmetrischen Rang-eins-Geraden. Unter der Orbitannahme braucht eine Volumendarstellung in beiden Fällen genau vier Koordinaten. Ersetzt man in einer Kopie der Eingabe außerhalb dieses Ordners −1 durch +1, so erhält man auf der Geraden Grad zwei. Ein Faktor Ω genügt dann für eine gewöhnliche Periode nicht mehr.

## Geltungsbereich

Vorausgesetzt sind eine elliptische Kurve über den rationalen Zahlen, ihre reelle Periode zu einem rationalen Differential und modulo Torsion unabhängige rationale Punkte. Y ist ihre Matrix der kanonischen Höhenpaarungen zum Ursprung und τ = 2πi. Für die unteren Schranken und Ausschlüsse in Satz B wird die Orbitschranke (O) von OpenAI vorausgesetzt. Die Konstruktionen für die oberen Schranken gelten unbedingt. Die Programme rechnen mit exakten Symbolen. Sie können weder die Herkunft der Eingabe von solchen Punkten prüfen noch (O) bestätigen oder aus einem Regulator eine Aussage über einen zentralen L-Wert folgern. Eine numerische Anpassung findet nicht statt.

Die JSON-Eingabe besteht aus Termen [Koeffizient, a, b, Paare]. Ein Term steht für den Koeffizienten mal τ hoch a mal Ω hoch b mal das Produkt der durch die Paare [i,j] bezeichneten Einträge Yᵢⱼ. Die Exponenten sind ganzzahlig. Rationale Koeffizienten wie "1/2" haben Nenner ungleich null, ganze Koeffizienten dürfen direkt als ganze Zahlen stehen. Die Indizes beginnen bei eins. Eine leere Paarliste bedeutet eine Konstante in Y. Wiederholte Paare ergeben Potenzen. Yᵢⱼ und Yⱼᵢ sind gleich. Das Programm fasst die Terme vor der Gradberechnung zusammen. Die leere Summe hat Grad null. Jede Ausgabezeile [a,b,j,d] beschreibt einen von null verschiedenen homogenen Anteil vom Grad j in Y und Grad d auf der Geraden. P bezeichnet gewöhnliche Perioden, P* erlaubt zusätzlich die Inversion von τ. Außerhalb von P steht bei Wan der JSON-Wert null. CM bedeutet komplexe Multiplikation. Das Programm prüft beide Fälle.

## Nachrechnung

- **core** prüft SHA256.tsv, die Python-Ausgaben und das JSON-Beispiel. Python ab 3.10 mit Standardbibliothek genügt. Die Referenzrechnung lief mit Python 3.12.13.
- **all** verwendet zusätzlich Lean 4.36.0 mit Std und leanchecker im Suchpfad. Die kleineren Optionen check, python und lean prüfen die Dateiliste, den Python-Teil bzw. den Lean-Teil. Die Dateiliste wird immer geprüft. Zusätzliche reguläre Dateien im obersten Ordner führen zum Abbruch. Die Python-Optimierung muss ausgeschaltet bleiben.
- **RankOne.py** vergleicht exakte Ränge von Koeffizientenbedingungen mit Weylschen Dimensionen und bei kleinen Parametern auch mit den Aufspannräumen von Minorenprodukten. Die Ränge werden über den rationalen Zahlen bestimmt.
- **Degree.py** prüft Determinanten bis zur Größe sechs und 1.056 einzelne Verteilungen der Potenzen in den beiden Fällen. Ohne Argumente erzeugt es die Ausgabe aus Degree.txt. Der Aufwand wächst mit der Zahl der Faktoren rasch.
- **Curves.py** kontrolliert Rechnungen über den rationalen Zahlen und endlichen Körpern für die drei Kurven und 224 Paare von Identitäten zu geränderten Determinanten und Adjunkten, auch für singuläre Matrizen.
- **Height.lean** prüft sechs elementare Identitäten und Folgerungen. Der Periodensatz und der gesamte Preprint sind nicht in Lean formalisiert. Die Referenzausgabe dokumentiert Axiome und Kernprüfung. Die Nachrechnung vergleicht die Axiomenlisten und führt leanchecker erneut aus.

Die Prüfsummenliste erfasst alle Dateien außer sich selbst. Die Textdateien dienen zum Vergleich mit der Referenzausgabe. Sie sind keine Eingaben der mathematischen Algorithmen. Für Aufsatz und Anhang gilt CC BY 4.0. Zitierte Arbeiten und fremde Software behalten ihre eigenen Bedingungen. KI-Systeme wirkten an Argumenten, Programmierung, Prüfungen und Darstellung mit. Die unabhängige fachliche Begutachtung steht aus.
