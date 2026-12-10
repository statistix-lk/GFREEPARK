# R Skripte für GFREEPARK

Diese zehn Skripte stammen aus den Arbeitsständen vom 6. bis 8. Dezember 2026 im lokalen Projektordner `GFREEPARK_Polakova`. Sie ergänzen die Analysen zur Manuskriptfassung v0.6 vom 30. Oktober 2026. Die Datumsordner erhalten die Zuordnung der einzelnen Auswertungen.

## Analysen und Abbildungen

| Aufgabe | Skript | Datum |
|---|---|---|
| Klinische Modelle, Immunanalysen, Baseline Tabelle und Teilnehmerdiagramm | [GFREEPARK_Hauptmanuskript.R](2026-12-06_Baseline_CONSORT/02_Analysis/GFREEPARK_Hauptmanuskript.R) | 6. Dezember 2026 |
| Explorative Zusammenhänge von FOXP3 mit Klinik und Metaboliten | [GFREEPARK_Nebenmanuskript.R](2026-12-06_Treg_Klinik_Manuskript/01_Analyse/GFREEPARK_Nebenmanuskript.R) | 6. Dezember 2026 |
| Grafikfunktion für bereits berechnete Korrelationen | [plot_correlation_map.R](2026-12-06_Treg_Klinik_Manuskript/01_Analyse/R/plot_correlation_map.R) | 6. Dezember 2026 |
| Analysen zu Aminosäuren und MoCA | [02_analyse.R](2026-12-07_MoCA_Aminosaeuren/01_Code/02_analyse.R) | 7. Dezember 2026 |
| Ergänzende Einflussdiagnostik zu Aminosäuren und MoCA | [04_diagnostik.R](2026-12-07_MoCA_Aminosaeuren/01_Code/04_diagnostik.R) | 7. Dezember 2026 |
| Gesonderte Nachrechnung der Modelle zu Aminosäuren und MoCA | [02_modelle_eigen.R](2026-12-07_MoCA_Aminosaeuren/07_Claude_Code/Pruefergebnisse/2026-12-08/02_modelle_eigen.R) | 8. Dezember 2026 |
| Klinische Nachrechnung mit Schwerpunkt MDS UPDRS III | [mds_updrs_iii_nachrechnung.R](2026-12-08_Claude_Korrektur_und_Nachrechnung/Klinische_Nachrechnung/mds_updrs_iii_nachrechnung.R) | 8. Dezember 2026 |
| Abgleich von Tabelle 3 | [tabelle3_pruefung.R](2026-12-08_Claude_Korrektur_und_Nachrechnung/Klinische_Nachrechnung/tabelle3_pruefung.R) | 8. Dezember 2026 |
| Abbildung 1 aus der klinischen Nachrechnung | [Figure1_MDS_UPDRS_III.R](2026-12-08_Claude_Korrektur_und_Nachrechnung/Figure1_MDS_UPDRS_III.R) | 8. Dezember 2026 |
| Abbildung 2 mit gepaarten FOXP3 Werten | [Figure2_FOXP3_paired.R](2026-12-08_Manuskript_Aenderungen/01_Abbildung/Figure2_FOXP3_paired.R) | 8. Dezember 2026 |

Die Skripte vom 8. Dezember ergänzen den zusammengeführten Code vom 6. Dezember. Die Nachrechnungen und die geänderten Abbildungen sind eigenständige Dateien. Die PDFs unter `manuscript/` gehören weiterhin zu v0.6.

## Eingaben und Ausführung

Der Ordner enthält Quellcode. Die Studiendaten, Zuordnungsdateien, gespeicherten Modelle und individuellen Diagnostikdateien bleiben außerhalb von GitHub. Einige Skripte verwenden lokale Vorgabepfade oder eine feste Ordnerstruktur. Die Datensätze müssen vor einem Rechenlauf lokal bereitgestellt werden.

Das Hauptskript benötigt `analysis_long.csv`, `source_List3.csv` und `tregs_input.csv`. Mit `--input-dir` und `--output-dir` werden Eingabe und Ausgabe gewählt. Das Nebenskript verwendet `paired_no_identifiers.csv` sowie für die breite Korrelationsmatrix die Eingaben der Hauptanalyse und den REDCap Export. Es unterstützt `--input-file`, `--output-dir`, `--signal-input-dir` und `--redcap-xml`. Beide Skripte zeigen ihre Optionen mit `--help`. Für Rechenläufe einen eigenen lokalen Ausgabeordner verwenden.

Die MoCA Auswertung erwartet `02_Daten/Paare.csv` relativ zum Ordner `2026-12-07_MoCA_Aminosaeuren`. Ihre lokale Datenaufbereitung erfolgt vor dem R Lauf. `04_diagnostik.R` benötigt außerdem die zuvor erzeugte Datei `03_Ergebnisse/Hauptvergleiche.csv`. Die Nachrechnung `02_modelle_eigen.R` erhält den gesondert vorbereiteten Datensatz `Datensatz_eigen.csv` und den Ausgabeordner als Argumente. Die Programme zur Datenaufbereitung sind nicht Teil dieser Sammlung von R Skripten.

Die klinische Nachrechnung erhält `analysis_long.csv`, die lokal aus REDCap erzeugte Datei `redcap_v3.csv` und einen Ausgabeordner als Argumente. Die Prüfung von Tabelle 3 erhält `analysis_long.csv`, `tregs_input.csv`, die bisherige Datei `Verlaufsgruppen.csv` und den Pfad der Ausgabedatei. Abbildung 1 liest die aggregierten Ergebnisse der klinischen Nachrechnung. Abbildung 2 erhält `tregs_input.csv` und einen vorhandenen Ausgabeordner als Argumente.

Die PNG Ausgabe mehrerer Grafikskripte nutzt Quartz auf macOS. Paketabhängigkeiten und weitere Pfade stehen im jeweiligen Skript. In diesem Ordner lässt `.gitignore` nur R Skripte, README Dateien und die Regeldatei selbst zur Versionierung zu.

## Übernahme vom 10. Dezember 2026

Die zehn Skripte wurden aus den angegebenen Datumsordnern übernommen. Identische Arbeitskopien und ältere Sicherungen sind nicht zusätzlich enthalten. Die im selben lokalen Projektordner abgelegten FOG Skripte betreffen eine separate Auswertung.

Alle zehn Skripte wurden mit R 4.6.2 auf gültige Syntax geprüft. Die Hilfeaufrufe der beiden zusammengeführten Hauptskripte wurden ausgeführt. Eine erneute Berechnung mit Studiendaten erfolgte bei dieser Übernahme nicht.
