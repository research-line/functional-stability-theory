# Reproduktion des Lean-Vergleichs zur Rangfrage von Birch und Swinnerton-Dyer

**Lukas Geiger · Reproduktionsdatensatz 1.0 · Lauf vom 20. Dezember 2026**
[Zenodo-Datensatz 1.0](https://doi.org/10.5281/zenodo.25467246) · [English](README.md) · [Messdaten](results.json) · [SHA-256](SHA256SUMS)

Der Datensatz dokumentiert einen formalen Vergleich. Er bewertet die Vermutung nicht. Der Comparator akzeptierte die Lösung für `WeierstrassCurve.Affine.Rat.weakBSD` und meldete, dass der Standardkernel von Lean sie angenommen hat. Eine separate Abfrage mit `#print axioms` ergab genau `propext`, `Classical.choice` und `Quot.sound`. Beide Prüfungen nutzten dieselbe Lean-Installation. Nanoda war ausgeschaltet.

[Formalisierung und vorgelegte Lösung](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/lean) stammen aus dem Projekt von OpenAI. Der Datensatz dokumentiert einen gesonderten Lauf. Er beansprucht keinen Beweis und keine Lösung eines Millennium-Problems. Das GitHub-Repository `research-line/functional-stability-theory` bündelt Materialien zu elliptischen Kurven nach Themen. Der Lauf prüft keine Aussage der funktionalen Stabilitätstheorie. Der Lauf enthält keine Kontrolle durch einen unabhängigen zweiten Kernel und belegt keine offizielle Anerkennung.

## Gegenstand

Es folgt eine informelle Lesart. Maßgeblich ist der Lean-Quelltext. Die [Rangaufgabe](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/ComparatorChallenges/BSD.lean) verlangt für jede elliptische Weierstraßkurve über ℚ eine meromorphe Fortsetzung der L-Reihe, die für Re(s) > 3/2 mit der Reihe übereinstimmt. Ihre Ordnung bei 1 soll dem ℤ-Rang der rationalen Punktgruppe entsprechen. Die [Konfiguration](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/ComparatorChallenges/BSD.json) wählt einen Satz aus und verlangt keine zu ergänzenden Definitionen. Das beabsichtigte `sorry` in der Aufgabenstellung erklärt die einzige Warnung zu einem Platzhalter. Der Comparator prüfte das separate [Lösungsmodul](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/BSD/WeakBSD.lean).

Die übrigen [Aufgaben der Familie 386](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/docs/386.md), darunter gesonderte Aussagen zur Endlichkeit von Tate–Schafarewitsch-Gruppen, gehörten nicht zu diesem Lauf. Die Rangaufgabe enthält keine Leitkoeffizientenformel über ℚ.

## Beobachtungen

| Schritt | Dauer | Beobachtung |
|---|---:|---|
| Kleine Kontrollen | 5 s | Passende Aussage akzeptiert, geänderte Aussage verworfen |
| Textabgleich der Importe | 2 s | 14.694 beim Textabgleich erfasste Module, 80.121.115 Byte |
| Bau der Lösung | 3 h 03 min 15 s | Lake meldete 23.635 Aufträge |
| Comparator | 1 h 35 min 31 s | 8.924 Aufträge für die Aufgabe. Standardkernel akzeptierte die Lösung |
| Axiomabfrage | 2 min 15 s | Genau die drei zugelassenen Axiome |

Die Positivkontrolle leitete aus `n ≤ a` und `a ≤ n` für natürliche Zahlen die Gleichheit `n = a` ab. Die Negativkontrolle bewies unter denselben Voraussetzungen und demselben Namen `testBound` die Gleichheit `n = n`. Der Comparator verwarf diese abweichende Aussage. Das kleine Beispiel lief separat. Das Kontrollskript lieferte 0 zurück, weil beide Ergebnisse der Erwartung entsprachen. Weder ein unzulässiges Axiom noch ein `sorry` in einer Lösung dienten als Negativkontrolle.

Die Zeiten stammen aus dem UTC-Protokoll. Die Axiomabfrage überschnitt sich mit dem Comparator. Alle fünf aufgeführten Schritte lieferten 0 zurück. Ein früherer Entpackversuch bei der Einrichtung scheiterte und gelang im zweiten Anlauf. Die Auftragszahlen schließen Abhängigkeiten und zwischengespeicherte Arbeit ein. Die SHA-256-Prüfsumme des kompilierten Lösungsmoduls stimmte beim Bau, beim Vergleich und bei der Axiomabfrage überein. Sie kennzeichnet die Moduldatei dieses Baus und erfasst deren Abhängigkeiten nicht.

## Angepasste Abhängigkeiten im ursprünglichen Lauf

Der Befehl `lake update` folgte den [Bauregeln des Projekts](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/lakefile.lean#L221-L396). Das Protokoll verzeichnet Kompatibilitätsanpassungen für elf Pakete vor der Auflösung der Abhängigkeiten und für 16 danach. Die beiden Listen in `results.json` nennen die Pakete. Die Änderungen stehen im [Patch-Verzeichnis am festgelegten Quellstand](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/patches) unter `<package>-lean4341.patch`. Zur ersten Gruppe gehören unter anderem `iut` und `elliptic-curves`, zur zweiten `AINTLIB` und `ClassFieldTheory`.

Das versionierte Manifest blieb unverändert. Die Mathlib-Revision in `results.json` nennt den darin festgelegten Quellstand. Mathlib steht in keiner der beiden Patchlisten. Die Revisionen erfassen die Arbeitskopien nach der Anpassung nicht vollständig. Für die angepassten Abhängigkeiten liegt keine gesonderte Gesamtprüfsumme vor. Der Textabgleich der Projektimporte prüft diese Änderungen nicht.

## Grenzen dieses Laufs

Beim Start des Comparators war die Lösung im selben Arbeitsverzeichnis bereits gebaut. Damit wich der Lauf von der [Voraussetzung einer frischen Prüfumgebung](https://github.com/leanprover/comparator/blob/d03acab154d269c06e60e4de7e4cc85deebff94b/README.md#L25-L55) ab. Vor dem Bau der Lösung, dem Vergleich und der Axiomabfrage bestätigte jeweils ein Test im betreffenden Lauf, dass das Anlegen eines AF_UNIX-Sockets gesperrt war. Diese Tests waren Momentaufnahmen. Der Lauf setzte zudem Vertrauen in die Projektkonfiguration, die Abhängigkeiten, den Mathlib-Cache, die isolierte Umgebung und den Lean-Kernel voraus. Die protokollierte Annahme betrifft die formale Aussage in der gegebenen Fassung. Der Datensatz prüft nicht, wie genau die Definitionen der L-Reihe, der meromorphen Fortsetzung, der Ordnung und des Ranges die klassische Vermutung abbilden. Er bewertet keine mathematischen Aussagen des Quellprojekts.

## Daten prüfen

Verwende Python ab Version 3.10 in diesem Verzeichnis. Der erste Befehl prüft die vier Dateiprüfsummen, die Zeitdifferenzen, die protokollierten Kontrollen, das Ziel und das erfasste Ergebnis. Das Prüfskript arbeitet vollständig offline. Besorge für den zweiten Befehl zunächst die oben verlinkte Aufgabenstellung, Konfiguration und Lösung am festgelegten Quellstand. Speichere die unveränderten Dateien in einem lokalen Verzeichnis unter den drei in `source_sha256` angegebenen Pfaden relativ zu `lean/`. Der Befehl vergleicht diese drei Dateien und prüft die Konfiguration.

```sh
python3 check.py
python3 check.py --inputs /pfad/zu/eingaben
```

Für eine lokale Kopie von `25d68c071b4859f800ddbe07a3d51f37830104d2` mit unveränderten LF-Zeilenenden dient `python3 check.py --lean-dir /pfad/zu/math/lean`. Das Skript wiederholt dann auch den Textabgleich der Projektimporte. Vom Lösungsmodul aus folgt es dem ersten Modul jeder erkannten Importzeile. Mathlib, Lean und Std bleiben außen vor. Es bildet eine Prüfsumme über sortierte Zeilen der Form `Modul SHA256`, verbunden durch LF ohne abschließenden Zeilenumbruch. Die ursprüngliche Heuristik kann wie Importe aussehende Zeilen in Blockkommentaren mitzählen. Fehlt für ein Modul außerhalb der drei ausgeschlossenen Namensräume die lokale Datei, bricht der Scan ab. Dieser Textvergleich kann den vollständigen Abhängigkeitsgraphen von Lean nicht zertifizieren.

Die Prüfungen starten Lean nicht und können die Echtheit des ursprünglichen Laufs nicht belegen. KI-Agenten verglichen die ausgewählten Werte mit den privaten Laufunterlagen. Die Auswahl erfasst Eingaben, fünf Hauptschritte und Kontrollen. Systemprotokolle enthalten Betriebsdetails und bleiben privat. Kompilierte Module, Caches und fremde Quelltexte sind ausgeschlossen. Vergleiche die Dateien vor der Ausführung mit dem [Zenodo-Eintrag](https://doi.org/10.5281/zenodo.25467246). Behalte LF-Zeilenenden bei. Eine mitgelieferte Prüfsummendatei belegt für sich genommen keine Herkunft.

## Empfehlung für einen frischen Vergleich

Die folgende Reihenfolge unterscheidet sich vom protokollierten Ablauf. Verwende eine frische, isolierte Linux-Umgebung mit einer systemd-Benutzersitzung und einem Konto ohne erhöhte Rechte. Baue Comparator und lean4export in einer separaten Umgebung mit Lean 4.34.1. Nutze die Revisionen in `results.json`. Die Programme `comparator`, `lean4export` und `landrun` müssen über PATH erreichbar sein. Beachte die [Projektanleitung](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/ComparatorChallenges/README.md) und die [Voraussetzungen des Comparators](https://github.com/leanprover/comparator/blob/d03acab154d269c06e60e4de7e4cc85deebff94b/README.md#L25-L55).

Beziehe eine frische [Arbeitskopie](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2) im angegebenen Stand. Prüfe Ziel, Importe, Baukonfiguration und Abhängigkeitsstände, bevor du ihnen vertraust. Bereite die Abhängigkeiten in `lean/` ohne Bau der Lösung vor. Falls du der Projektanleitung mit `lake update` folgst, brich bei einer Änderung des versionierten Manifests ab. Nutze `lake exe cache get` nur bei vertrauenswürdigem Cache. Starte zuerst den Comparator, ohne die Lösung in dieser Umgebung vorab zu bauen oder die Axiome abzufragen. Die systemd-Einschränkung blockiert das Anlegen von Unix-Domain-Sockets durch den Vergleichsprozess.

```sh
set -eu
git diff --exit-code HEAD -- lake-manifest.json lakefile.lean lean-toolchain
systemd-run --user --pty --property=RestrictAddressFamilies=~AF_UNIX \
  -E PATH="$PATH" --working-directory="$PWD" -- \
  lake env comparator ComparatorChallenges/BSD.json
```

Nach erfolgreichem Vergleich kannst du die Axiome separat in einer isolierten Umgebung mit gebautem Lösungsmodul abfragen.

```sh
printf '%s\n' 'import OAI.NumberTheory.BSD.WeakBSD' '#print axioms WeierstrassCurve.Affine.Rat.weakBSD' | lake env lean --stdin
```

Vergleiche das Urteil des Kernels und die Axiome mit den Angaben oben. Bei einem neuen Bau können Laufzeiten und Prüfsummen der Binärdateien abweichen. Die empfohlene Reihenfolge wurde für diese Veröffentlichung nicht erneut ausgeführt.

## Urheberschaft und Methoden

Lukas Geiger hat die Reproduktion beauftragt, die Veröffentlichung autorisiert und trägt die Verantwortung für diese Ausgabe. Der eigene Datensatz und das Prüfskript stehen unter [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Für die verlinkten Projekte gelten deren eigene Lizenzen. KI unterstützte die Ausführung und Auswertung des Laufs, die Erfassung und Prüfung der Ergebnisse, die Programmierung, den Text und die Übersetzung. KI-Agenten verglichen die Eingaben mit den festgelegten Quellen und prüften die Positiv- und Negativkontrollen. Diese Konsistenzprüfungen ersetzen kein unabhängiges externes Audit.
