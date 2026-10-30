# Private Eingabedaten

Für eine vollständige Neuberechnung werden diese zwei **bereits aufbereiteten** CSV-Dateien benötigt:

| Datei | Verwendung |
|---|---|
| `analysis_long.csv` | Longitudinale Auswertungsdatei einschließlich klinischer Endpunkte, Medikation, Gangparametern, Labor und NMR |
| `source_List3.csv` | Ergänzende Felder für BDI und CRF-Ereignisflags; Abgleich über `record_id` und `event` |

Version 0.6 verwendet unverändert dieselben bereinigten Eingabedateien wie die Ausgangsfassung v0.5. Die zugehörigen Prüfsummen sind unverändert. Das Skript beginnt bei diesen Eingabedateien; es rekonstruiert nicht die vorgelagerte Bereinigung aus dem ursprünglichen Excel-Export. Die Eingabedateien müssen zwischen berechtigten Personen separat über einen geeigneten geschützten Weg bereitgestellt werden.

Die feste v0.6-Auswertung erwartet 285 Zeilen in `analysis_long.csv`, davon 284 auswertbare Besuche bei 57 Personen mit `longitudinal_eligible == 1`. Verwendet werden die Besuche 1, 2, 4, 5 und 6. Vorhandene Datenentscheidungen einschließlich offener Autorenfragen werden übernommen. Doppelte Schlüssel in `source_List3.csv` werden wie in der Ausgangsanalyse auf den ersten Eintrag reduziert.

Das Skript prüft unter anderem die Eindeutigkeit der auswertbaren Person-Besuch-Kombinationen, Fallzahlen, die Übereinstimmung von LEDD/MDS-UPDRS III zwischen Dateien und Plausibilität der abgeleiteten PDQ-/PSQI-Skalen. Eine andere Datenfassung muss fachlich geprüft werden, bevor sie an die Stelle der v0.6-Daten tritt.

Alle Spaltennamen sind in [INPUT_COLUMNS.csv](../docs/INPUT_COLUMNS.csv) dokumentiert. Die Prüfsummen des lokal verwendeten Ausgangsstands stehen in [INPUT_SHA256.csv](../verification/INPUT_SHA256.csv). Diese Dateien enthalten keine Teilnehmerwerte.

Dateien können lokal in diesen Ordner gelegt werden oder außerhalb des Repositorys bleiben:

```sh
Rscript R/GFREEPARK_analysis.R --data-dir="/Pfad/zu/privaten/Studiendaten"
```

`.gitignore` schließt sämtliche Dateien dieses Ordners außer dieser Anleitung aus. Rohdaten, individuelle Modellobjekte und Diagnostikdateien nicht mit `git add -f` aufnehmen.
