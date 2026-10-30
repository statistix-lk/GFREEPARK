# Validierung der Repository-Fassung

Prüfdatum **30. Oktober 2026**. Geprüft wurde die technische Zusammenführung für Manuskript und Supplement **v0.6** auf Grundlage des unveränderten Datensatzes der Ausgangsfassung v0.5.

## Ergebnisse

| Prüfung | Ergebnis |
|---|---|
| LuaLaTeX-Manuskript | Erfolgreich gebaut, 24 Seiten |
| LuaLaTeX-Supplement | Erfolgreich gebaut, 15 Seiten |
| LaTeX-Fehler / überlaufende Boxen | Keine |
| Sichtkontrolle | Alle 39 Dokumentseiten als gerenderte Seitenübersicht geprüft |
| Aktualisierung auf v0.6 | Versionsangaben aktualisiert; betroffene Angaben an den R-Zahlenexport gebunden; alle 14 Abbildungen aus dem validierten Lauf ersetzt |
| Zahlenexport | 20 LaTeX-Makros direkt aus den berechneten CSV-Dateien, einschließlich Vollpräzisionskommentaren |
| R-Syntax | Erfolgreich geprüft |
| Formatierung | Einrückung, Leerraum und semantisch äquivalente Klammerung; zusätzlich portabler gespeicherter Formelaufruf für explorative GLS-Modelle |
| Ausführung aller R-Abschnitte | Erfolgreich mit den lokalen v0.5-Eingabedaten; nach Korrektur des gespeicherten Modellaufrufs wurden Abschnitte 03–06 erneut ausgeführt |
| Ergebnisabgleich | **47 CSV-Dateien**, **22.928 numerische Zellen** und **14.128 Text-/Leerzellen** geprüft |
| Vergleich | 45 Dateien innerhalb absoluter/relativer Toleranz 1e-7; 2 Dateien mit gesondert dokumentierten Abweichungen der angenäherten Freiheitsgrade, unverändert in Manuskriptrundung |
| Größte absolute numerische Abweichung | 0.000312112 |
| Abbildungen aus R | Alle 14 PDFs erzeugt (1–7 und S1–S7) |
| Studien-/Gesprächsdaten im Repository | Keine Rohdaten und kein WhatsApp-Export |

Der Vergleich mit dem Ausgangsstand umfasst die weiterhin verwendeten ANCOVA-/Metabolom-Ergebnisse, longitudinalen Ergebnisse und explorativen Analysen. Zeilenfolge, Spalten und Textzellen wurden ebenfalls verglichen. Die rein beschreibende Bezeichnung des ANCOVA-Vergleichs wurde vereinheitlicht. Die ursprünglichen Ergebnisdateien dienen nur lokal als Prüfreferenz. Im aktuellen Dateibaum liegen ausschließlich die v0.6-Dokumente.

**Numerische Besonderheit:** In 15 Zellen von `LEDD_conditional.csv` und `MoCA_education_sensitivity.csv` unterscheiden sich Konfidenzgrenzen beziehungsweise p-Werte geringfügig von den gespeicherten Referenzergebnissen. Die verwendete `emmeans`-Methode `appx-satterthwaite` schätzt ihre Parameter durch zufällige Störungen und Modellneuberechnungen. Der neue vollständige Rechenweg verwendet keine alten Sensitivitäts-Caches. Die Effektschätzer stimmen überein; sämtliche Unterschiede sind kleiner als 0,000313 bei Konfidenzgrenzen und 0,000037 bei p-Werten. Alle betroffenen Angaben bleiben bei der im Manuskript dargestellten Präzision unverändert. Diese Zellen werden ausdrücklich als `PASS_REPORTED_PRECISION` gekennzeichnet und nicht als identisch ausgegeben. Einzelheiten mit Referenz- und Neuberechnungswerten: [NUMERICAL_VARIATION.csv](NUMERICAL_VARIATION.csv).

**Technische Korrektur:** Die explorativen GLS-Modelle speichern nun die aufgelöste Formel im Modellaufruf. Damit kann `emmeans` innerhalb seines eigenen Namensraums die für die Freiheitsgradapproximation erforderlichen Modelle erneut schätzen. Der ursprüngliche Aufruf mit dem nur lokal gültigen Namen `form` war nach der Zusammenführung nicht auflösbar. Modellformel, Koeffizienten, Kovarianzstruktur und Inferenzmethode wurden nicht geändert. Die 40 explorativen Tests stimmen innerhalb der strengen numerischen Toleranz mit den Referenzdateien überein.

Details: [RESULT_COMPARISON.csv](RESULT_COMPARISON.csv). Laufzeitumgebung: [sessionInfo.txt](sessionInfo.txt), [package_versions.csv](package_versions.csv). Die Paketversionen sind eine Dokumentation des geprüften Laufs, kein automatischer Paket-Lock.

## Grenzen der Prüfung

Die Eingabedaten wurden unverändert verwendet. Diese Prüfung bestätigt Rechenreproduktion und technische Vollständigkeit. Sie klärt keine offenen Autorenfragen, validiert nicht die vorgelagerte Rohdatenbereinigung und stellt keine wissenschaftliche Freigabe dar. Die neue v0.6-Autorenfassung übernimmt die Neuberechnung. Die übrigen wissenschaftlichen Texte, Modelle und offenen Autorenfragen wurden nicht geändert.

Alle 14 mitgelieferten v0.6-Abbildungen wurden aus dem geprüften Rechenlauf neu erzeugt und in die Dokumente übernommen. Die betroffenen Text-/Tabellenwerte stammen aus `manuscript/numeric_results.tex`. Andere Grafikbibliotheken oder Ersatzschriften können das Erscheinungsbild leicht verändern. R gibt die üblichen `emmeans`-Hinweise bei Mittelwerten aus Modellen mit Interaktionen aus; diese wurden nicht als fehlgeschlagene Modellberechnungen gewertet. Die inferenzstatistische Interpretation bleibt die des Manuskripts.

## Umfang des Skripts

Die Berechnungen setzen bei `analysis_long.csv` und `source_List3.csv` an. Unabhängige frühere Export-/Kontrollskripte und alte Textgeneratoren werden nicht mitverteilt. Die vollständig berichtete 40-Test-Familie bleibt erhalten. Die außerhalb der Arbeit vorbereitete zusätzliche 13-Test-Familie wurde nicht aufgenommen.

## Direkte LuaLaTeX-Aktualisierung

Die Neuberechnungswerte ersetzen die manuell gesetzten Zahlen in den vier LEDD-bedingten Zellen von Tabelle S3 und im Bildungsjahre-adjustierten MoCA-Satz. Da die Unterschiede unterhalb der dort gezeigten Präzision liegen, bleibt der gedruckte Zahlenwert gleich. Die LaTeX-Quelle referenziert jetzt die neu berechneten Werte ausdrücklich über Makros; Vollpräzisionskommentare machen die Aktualisierung nachvollziehbar. p-Werte, die dort bisher nicht gedruckt waren, wurden nicht neu in den Artikel eingefügt.

Alle Angaben zum Versionierungsstand lauten nun v06 / Version 06. Die beiden neu kompilierten PDFs und alle eingebundenen Dateien wurden erneut geprüft.
