# GFREEPARK

## Aktuelle R Skripte

Die [R Skripte vom 6. bis 8. Dezember 2026](R/2026-12/README.md) enthalten die zusammengeführten Analysen für Hauptmanuskript und Nebenmanuskript, die Auswertung zu Aminosäuren und MoCA sowie die jüngsten klinischen Nachrechnungen und Abbildungen. Die Begleitnotiz beschreibt die zehn Dateien und ihre Eingaben.

## Manuskript und Supplement v0.6

Die folgenden Abschnitte beschreiben den Stand vom 30. Oktober 2026. Die neueren R Skripte sind separat dokumentiert.

**Arbeitsstand vom 30. Oktober 2026 für die Zusammenarbeit von Kamila Poláková und Lucie Kretzler.**

*Gluten-free diet in Parkinson’s disease — The GFREEPARK randomised, rater-blinded, 12-month trial*

Der Ordner `manuscript/` enthält die Autorenfassung **0.6 (v06 / Version 06)** von Manuskript und Supplement. Sie beruht auf dem vollständig neu berechneten Analysestand vom 30. Oktober 2026. Die betroffenen LuaLaTeX-Zahlen werden direkt aus dem R-Ergebnisexport übernommen; alle 14 Abbildungen wurden aus dem geprüften Lauf neu erzeugt. Die Analysen zu v0.6 stehen in einem einzigen Skript.

Die Dokumente wurden mit LuaLaTeX gebaut und die Analysen geprüft. Die technische Dokumentation steht in der [Validierung](verification/VALIDATION.md).

## Direkt öffnen

| Inhalt | Datei |
|---|---|
| Manuskript als PDF | [main.pdf](manuscript/main.pdf) |
| Supplement als PDF | [supplement.pdf](manuscript/supplement.pdf) |
| LuaLaTeX-Hauptdatei des Manuskripts | [main.tex](manuscript/main.tex) |
| LuaLaTeX-Hauptdatei des Supplements | [supplement.tex](manuscript/supplement.tex) |
| Aus R erzeugte Zahlen für beide LuaLaTeX-Dokumente | [numeric_results.tex](manuscript/numeric_results.tex) |
| Vollständige Analysen und alle 14 Abbildungen | [GFREEPARK_analysis.R](R/GFREEPARK_analysis.R) |
| Zuordnung von Tabellen und Abbildungen zum Code | [Analyseübersicht](docs/ANALYSIS_MAP.md) |
| Datenanforderungen | [data/README.md](data/README.md) |
| Prüfung der Zusammenführung | [Validierung](verification/VALIDATION.md) |

## Ordnerübersicht

```text
R/
  GFREEPARK_analysis.R       Ein einziges Analyseskript
manuscript/
  main.tex / main.pdf       Manuskript v0.6
  supplement.tex / .pdf     Supplement v0.6
  sections/                Text, Literatur und Autorenfragen
  tables/                  Gesetzte Tabellen
  figures/                 Aktuelle Abbildungen als Vektorgrafiken
  fonts/                   Mitgelieferte Schriften samt Lizenzen
  numeric_results.tex      Aus R exportierte aktuelle Zahlen
  build.lua                Beide PDFs mit LuaLaTeX bauen
docs/                      Analyseübersicht und Reproduzierbarkeit
data/                      Anleitung; keine Teilnehmerdaten
verification/              Technische Prüfergebnisse
```

## PDFs aus LuaLaTeX bauen

Eine aktuelle TeX-Live- oder MacTeX-Installation mit **LuaLaTeX**, **latexmk** und **texlua** wird benötigt. Die verwendeten Schriften liegen bereits im Repository.

Vom Repository-Hauptordner aus:

```sh
texlua manuscript/build.lua
```

Alternativ im Ordner `manuscript/`:

```sh
latexmk -lualatex -interaction=nonstopmode -halt-on-error main.tex
latexmk -lualatex -interaction=nonstopmode -halt-on-error supplement.tex
```

Die beiden Hauptdateien lassen sich auch in einem LaTeX-Editor mit dem Compiler **LuaLaTeX** öffnen. `main.tex` ist das Manuskript, `supplement.tex` das eigenständige Supplement. Alle Unterordner müssen mitkopiert werden.

## Analysen ausführen

Das Skript liest zwei **bereits aufbereitete Studiendateien** aus einem lokalen Verzeichnis. Sie sind aus Datenschutzgründen nicht Teil dieses Repositorys. Für die genaue Herkunft, Struktur und die eingefrorenen Datenentscheidungen siehe [Datenanforderungen](data/README.md).

Pakete einmalig in R installieren:

```r
install.packages(c(
  "dplyr", "tidyr", "nlme", "lme4", "lmerTest", "emmeans", "mice",
  "jsonlite", "sandwich", "lmtest", "ggplot2", "patchwork", "ragg", "scales"
))
```

Im Repository-Hauptordner ausführen:

```sh
Rscript R/GFREEPARK_analysis.R --data-dir="/Pfad/zu/privaten/Studiendaten"
```

Mit festem Ausgabeziel:

```sh
Rscript R/GFREEPARK_analysis.R \
  --data-dir="/Pfad/zu/privaten/Studiendaten" \
  --output-dir="/Pfad/zu/neuem/Analyselauf"
```

Das Ausgabeziel muss neu sein. Ohne `--output-dir` entsteht ein neuer Zeitstempelordner unter `output/`. So bleiben frühere lokale Rechenläufe erhalten. Das Skript benötigt keine historischen Projektordner, keine weiteren R-Skripte und keine Internetverbindung während der Analyse. Je nach Rechner dauert die vollständige Neuberechnung mehrere Minuten.

Mit `--skip-figures` werden alle Analysen ohne Abbildungen berechnet; `--help` zeigt die Optionen. Die geprüften Paketversionen stehen in [package_versions.csv](verification/package_versions.csv). Neue Paketversionen können geringfügig andere numerische oder grafische Ergebnisse liefern.

Die Berechnung erzeugt CSV-Ergebnisse, Modellobjekte, Abbildungen und eine Sitzungsdokumentation im gewählten Ausgabeordner. Dazu gehören auch individuelle Diagnostikdateien. **Diese lokalen Dateien gehören nicht auf GitHub.** `data/` und `output/` sind über `.gitignore` geschützt; externe Ausgabeordner müssen ebenfalls privat bleiben.

Der R-Lauf verändert die mitgelieferten Dokumente nicht direkt. Er schreibt außerdem `latex/numeric_results.tex` mit den neu berechneten Werten und deren vollständiger Präzision in Kommentaren. Beide LuaLaTeX-Hauptdateien binden diese Datei ein. Nach Prüfung eines neuen Rechenlaufs werden der Export nach `manuscript/numeric_results.tex` und die geprüften PDF-Abbildungen nach `manuscript/figures/` übernommen und beide Dokumente neu gebaut. Genau dieser Abgleich wurde für v0.6 durchgeführt.

Die betroffenen Text-/Tabellenangaben sind die LEDD-bedingten 12-Monats-Kontraste in Tabelle S3 und der für Bildungsjahre adjustierte MoCA-Vergleich im Manuskript. Die ursprüngliche Darstellungspräzision bleibt erhalten; es wird keine zusätzliche Genauigkeit vorgetäuscht.

## Analyseumfang von v0.6

- Baselinebeschreibung, ANCOVA-Vergleiche und Sensitivitätsanalysen.
- Longitudinale MMRM-Modelle, Verlaufsschätzer, LEDD-Analysen, MoCA und Responderanalysen.
- NMR-Metabolom und deskriptive Zusammenfassung der dokumentierten CRF-Ereignisfelder.
- Die vollständige im Supplement berichtete Familie von 40 explorativen Tests sowie HC3- und Einflussdiagnostik.
- Abbildungen 1–7 und S1–S7 mit den für v0.6 verwendeten Berechnungen.

Die separat vorbereiteten **13 zusätzlichen Tests** zu gastrointestinalen Symptomen, PDQ-39-Domänen und dem globalen O’Brien-Test sind noch nicht in Manuskript oder Supplement v0.6 aufgenommen. Sie sind deshalb nicht Bestandteil des Analysestands v0.6. Ebenso fehlen historische Manuskriptfassungen, Rohdaten, Gesprächsarchive und Arbeitsdossiers.

## Wissenschaftlicher Status

Dies ist eine **Autoren-Arbeitsfassung**, keine Einreichungs- oder Veröffentlichungsfreigabe. Die bestehenden AQ-Markierungen und [Autorenfragen](manuscript/sections/author_queries.tex) bleiben Bestandteil des Manuskripts. Die technische Reproduktion bestätigt die Zusammenführung des Codes; sie ersetzt weder die Klärung der offenen Datenfragen noch die fachliche Freigabe durch die Autoren.

## Zusammenarbeit

Das Repository ist privat. Kamila kann nach Einrichtung ihres GitHub-Kontos als Mitwirkende hinzugefügt werden. Ein Link allein gewährt noch keinen Zugriff. Zum lokalen Arbeiten das gesamte Repository klonen oder als ZIP herunterladen. Es wurde keine offene Nutzungslizenz für Manuskript und Analysen vergeben; die mitgelieferten Schriftlizenzen gelten jeweils für die Schriften.
