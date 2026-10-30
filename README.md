# GFREEPARK · Manuskript und Supplement v0.5

**Arbeitsstand vom 30. Oktober 2026 für die Zusammenarbeit von Kamila Poláková und Lucie Kretzler.**

*Gluten-free diet in Parkinson’s disease — The GFREEPARK randomised, rater-blinded, 12-month trial*

Dieses Repository enthält ausschließlich die aktuelle Autorenfassung **0.5** von Manuskript und Supplement. In den Originaldokumenten heißt sie **v05 / Version 05**. Die wissenschaftlichen Texte, Tabellen, Abbildungen und offenen Autorenfragen entsprechen dieser Fassung. Der R-Code ist in **einem einzigen, vollständig ausführbaren und einheitlich formatierten Skript** zusammengeführt.

## Direkt öffnen

| Inhalt | Datei |
|---|---|
| Manuskript als PDF | [main.pdf](manuscript/main.pdf) |
| Supplement als PDF | [supplement.pdf](manuscript/supplement.pdf) |
| LuaLaTeX-Hauptdatei des Manuskripts | [main.tex](manuscript/main.tex) |
| LuaLaTeX-Hauptdatei des Supplements | [supplement.tex](manuscript/supplement.tex) |
| Vollständige Analysen und alle 14 Abbildungen | [GFREEPARK_analysis.R](R/GFREEPARK_analysis.R) |
| Zuordnung von Tabellen und Abbildungen zum Code | [Analyseübersicht](docs/ANALYSIS_MAP.md) |
| Datenanforderungen | [data/README.md](data/README.md) |
| Prüfung der Zusammenführung | [Validierung](verification/VALIDATION.md) |

## Ordnerübersicht

```text
R/
  GFREEPARK_analysis.R       Ein einziges Analyseskript
manuscript/
  main.tex / main.pdf       Manuskript v0.5
  supplement.tex / .pdf     Supplement v0.5
  sections/                Text, Literatur und Autorenfragen
  tables/                  Gesetzte Tabellen
  figures/                 Aktuelle Abbildungen als Vektorgrafiken
  fonts/                   Mitgelieferte Schriften samt Lizenzen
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

Die mitgelieferten v0.5-Dokumente werden durch den R-Lauf nicht verändert. Änderungen an Texten, Tabellen oder Abbildungen werden nach fachlicher Prüfung ausdrücklich in die LuaLaTeX-Quellen übernommen.

## Enthaltener Analyseumfang

- Baselinebeschreibung, ANCOVA-Vergleiche und Sensitivitätsanalysen.
- Longitudinale MMRM-Modelle, Verlaufsschätzer, LEDD-Analysen, MoCA und Responderanalysen.
- NMR-Metabolom und deskriptive Zusammenfassung der dokumentierten CRF-Ereignisfelder.
- Die vollständige im Supplement berichtete Familie von 40 explorativen Tests sowie HC3- und Einflussdiagnostik.
- Abbildungen 1–7 und S1–S7 mit den für v0.5 verwendeten Berechnungen.

Die separat vorbereiteten **13 zusätzlichen Tests** zu gastrointestinalen Symptomen, PDQ-39-Domänen und dem globalen O’Brien-Test sind noch nicht in Manuskript oder Supplement v0.5 aufgenommen. Sie sind deshalb nicht Bestandteil dieses Repositorys. Ebenso fehlen historische Manuskriptfassungen, Rohdaten, Gesprächsarchive und Arbeitsdossiers.

## Wissenschaftlicher Status

Dies ist eine **Autoren-Arbeitsfassung**, keine Einreichungs- oder Veröffentlichungsfreigabe. Die bestehenden AQ-Markierungen und [Autorenfragen](manuscript/sections/author_queries.tex) bleiben Bestandteil des Manuskripts. Die technische Reproduktion bestätigt die Zusammenführung des Codes; sie ersetzt weder die Klärung der offenen Datenfragen noch die fachliche Freigabe durch die Autoren.

## Zusammenarbeit

Das Repository ist privat. Kamila kann nach Einrichtung ihres GitHub-Kontos als Mitwirkende hinzugefügt werden. Ein Link allein gewährt noch keinen Zugriff. Zum lokalen Arbeiten das gesamte Repository klonen oder als ZIP herunterladen. Es wurde keine offene Nutzungslizenz für Manuskript und Analysen vergeben; die mitgelieferten Schriftlizenzen gelten jeweils für die Schriften.
