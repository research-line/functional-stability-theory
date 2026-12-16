# Selmergruppen aus einer zyklotomischen Reihe

Lukas Geiger · Rechenanhang · Dezember 2026

[English](README.md)

## Drei Kurven

Entpacke die ZIP-Datei in einen leeren Ordner. Öffne **Transitions.html** in einem Browser. Die Darstellung funktioniert offline. Stelle den Ausgangsexponenten zunächst auf eins, dann auf zwei und drei. Bei zwei stimmen die zweite und die dritte Kurve noch überein. Bei drei ist ein Bild trivial und das andere die ganze Zielgruppe. Verschiebst du die rote Lampe, ändert sich der Preis für dieselbe Information. Das letzte Beispiel vergleicht zwei abstrakte Gruppen gleicher Gesamtlänge.

## Eigene Koeffizienten einsetzen

Wechsle in den Ordner mit Replay.py. Das Hauptprogramm **Profiles.py** benötigt nur die Python-Standardbibliothek. Gib die Bewertungen der Koeffizienten von S^(d+2i) ab i = 0 an. Dabei ist d die Ordnung in S. None bezeichnet einen Nullkoeffizienten. Am Ende darfst du Nullen weglassen. Brich bei einer unendlichen Reihe erst ab, wenn die fehlenden Terme die obere Schranke bis zur letzten betrachteten Stufe nicht mehr verändern können. Die Eingabe beschreibt ein Ideal. Im Grad null muss der Einheitenfaktor daher kein Quadrat sein.

```python
from Profiles import Model, group
m = Model(0, [6, None, None, 0], 0, 3)
print(m.M)
print(list(m.spectrum(3, 2, [(3, 1, 0, 0)])))
print(m.least([(3, 1, 0, 0), (3, 2, 4, 4)]))
print(m.representatives(m.least(group(3, 2, [1, 1]))))
```

Hier ist G = p⁶ + S⁶, der Korang null und die letzte Stufe drei. Die vier Ausgaben sind (0, 6, 6, 6), [0, 2], None und (2, 1). Obere Schranke und kleinstes verträgliches Profil beginnen mit Index null. Größen sind Logarithmen zur Basis p. Ein Tupel (b, a, l, u) beschränkt die Bildgröße beim Übergang von Exponent b zu Exponent a. None lässt eine Grenze frei. Für einen genauen Gruppentyp steht group(b, a, lengths) zur Verfügung. Liste jede positive Länge mit ihrer Vielfachheit auf. Die Methode representatives nimmt ein zulässiges ganzes Profil entgegen, entfernt die unendlichen Spalten und behält von jedem endlichen Paar eine Länge. Das Programm löst das abstrakte Matrixproblem. Es entscheidet nicht, ob es zu einem bestimmten Profil eine elliptische Kurve gibt.

Profiles.horizon(d, v, c) gibt den kleinsten Exponenten zurück, der bei diesen Koeffizienten und diesem Korang alle Diagramme unterscheidet. Null bedeutet Eindeutigkeit ohne Beobachtung. None bedeutet, dass es keine solche endliche Stufe gibt. Lasse c für freien Korang weg. Gib die tatsächlichen Bewertungen am Index d und für d = 0 auch am Index zwei an.

## Nachrechnung

Lass die Zusicherungen in Python aktiviert. Lege zusätzliche Dateien außerhalb des entpackten Ordners ab. Das Verzeichnis SHA256.tsv erfasst alle Dateien auf der obersten Ebene außer sich selbst. Die Textdateien neben den Programmen dienen als Vergleichsausgaben. Die beiden Manin-Tabellen sind mathematische Eingaben.

```
python -B Replay.py check
python -B Replay.py core
python -B Replay.py lean
python -B Replay.py sage
python -B Replay.py all
```

- **check** prüft die Dateiliste und die Prüfsummen. Jeder weitere Aufruf schließt diese Prüfung ein. **core** führt die Python-Tests und die unabhängige Intervallrechnung aus. Die Referenzumgebung ist Python 3.12.13 mit python-flint 0.9.0. Verwende dieselbe Version für identische Intervallausgaben. **all** ergänzt Lean und Sage.
- **Exhaust.py** zählt die Listen über die Koeffizientenbedingungen auf und vergleicht die Lösungsmengen. **Pencils.py** konstruiert polynomiale Matrizen und kontrolliert die Determinanten an genügend vielen ganzen Stellen, um die Polynomidentitäten nachzuweisen. Das Programm setzt eine ungerade Primzahl p voraus.
- **Points.py** prüft zwei Punktreduktionen auf 2724a1. **LineCheck.py** prüft zwei ganzzahlige Repräsentanten der Symbolgeraden und berechnet die zyklotomischen Summen. Tabellen und Elimination stammen aus dem [Anhang zum ersten Paper](https://doi.org/10.5281/zenodo.25245178). Die Punktreduktion beruht auf dem [Anhang zur Höhenrechnung](https://doi.org/10.5281/zenodo.25254738).
- **Independent.py** zählt die Spuren bei Primzahlen direkt aus. Es schätzt ein Mellin-Integral für 2724a1 ab und schließt die reelle Periode und das Doppelte der normierten Symbole bei drei Nennern für 321398d1 ein. Dieser Teil beansprucht in core die meiste Zeit.
- **Lift.lean** beweist das ganzzahlige Interpolationslemma und sechs weitere elementare Aussagen mit Std. Lean 4.36.0 und leanchecker müssen im Suchpfad liegen. Das Prüfprogramm vergleicht alle sieben Axiomenlisten und ruft anschließend den getrennten Prüfer auf. Die Formalisierung umfasst weder die Iwasawa-Theorie noch den Realisierungssatz.
- **Explore.py** verwendet SageMath 10.8. Setze SAGE_PYTHON auf das Python-Programm einer Umgebung mit Sage. Nimm die Programme dieser Umgebung in den Suchpfad auf. Das Skript kontrolliert lokale Daten und wiederholt zwei erfolglose Suchen mit Modulsymbolen. Plane dafür einige Minuten ein. Der Vergleich lässt nur den Sage-Hinweis zur hohen Zahl der Summanden aus. Die beiden Suchen sind numerische Befunde und gehen in keinen Beweis ein.

Veröffentlicht unter CC BY 4.0. Für zitierte Arbeiten und fremde Software gelten die jeweiligen Bedingungen. KI-Systeme wirkten an Argumenten, Programmierung, Prüfung und Darstellung mit. Eine unabhängige fachliche Begutachtung steht aus.
