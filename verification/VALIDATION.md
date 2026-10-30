# Validierung der Repository-Fassung

Prüfdatum **30. Oktober 2026**. Geprüft wurde die technische Zusammenführung für Manuskript und Supplement **v0.5**.

## Ergebnisse

| Prüfung | Ergebnis |
|---|---|
| LuaLaTeX-Manuskript | Erfolgreich gebaut, 24 Seiten |
| LuaLaTeX-Supplement | Erfolgreich gebaut, 15 Seiten |
| LaTeX-Fehler / überlaufende Boxen | Keine |
| Sichtkontrolle | Alle 39 Dokumentseiten als gerenderte Seitenübersicht geprüft |
| Originaltreue der Dokumente | Alle 55 Dateien des gelieferten v0.5-LuaLaTeX-Pakets unverändert übernommen |
| R-Syntax | Erfolgreich geprüft |
| Formatierung | Einrückung, Leerraum und semantisch äquivalente Klammerung; zusätzlich portabler gespeicherter Formelaufruf für explorative GLS-Modelle |
| Ausführung aller R-Abschnitte | Erfolgreich mit den lokalen v0.5-Eingabedaten; nach Korrektur des gespeicherten Modellaufrufs wurden Abschnitte 03–06 erneut ausgeführt |
| Ergebnisabgleich | **47 CSV-Dateien**, **22.928 numerische Zellen** und **14.128 Text-/Leerzellen** geprüft |
| Vergleich | 45 Dateien innerhalb absoluter/relativer Toleranz 1e-7; 2 Dateien mit gesondert dokumentierten Abweichungen der angenäherten Freiheitsgrade, unverändert in Manuskriptrundung |
| Größte absolute numerische Abweichung | 0.000312112 |
| Abbildungen aus R | Alle 14 PDFs erzeugt (1–7 und S1–S7) |
| Studien-/Gesprächsdaten im Repository | Keine Rohdaten und kein WhatsApp-Export |

Der numerische Vergleich umfasst die in v0.5 weiterverwendeten ANCOVA-/Metabolom-Ergebnisse, longitudinalen Ergebnisse und explorativen Analysen. Zeilenfolge, Spalten und Textzellen wurden ebenfalls verglichen. Die rein beschreibende Bezeichnung des ANCOVA-Vergleichs wurde vereinheitlicht. Die ursprünglichen Ergebnisdateien dienen nur lokal als Prüfreferenz und sind nicht als ältere Fassungen im Repository enthalten.

**Numerische Besonderheit:** In 15 Zellen von `LEDD_conditional.csv` und `MoCA_education_sensitivity.csv` unterscheiden sich Konfidenzgrenzen beziehungsweise p-Werte geringfügig von den gespeicherten Referenzergebnissen. Die verwendete `emmeans`-Methode `appx-satterthwaite` schätzt ihre Parameter durch zufällige Störungen und Modellneuberechnungen. Der neue vollständige Rechenweg verwendet keine alten Sensitivitäts-Caches. Die Effektschätzer stimmen überein; sämtliche Unterschiede sind kleiner als 0,000313 bei Konfidenzgrenzen und 0,000037 bei p-Werten. Alle betroffenen Angaben bleiben bei der im Manuskript dargestellten Präzision unverändert. Diese Zellen werden ausdrücklich als `PASS_REPORTED_PRECISION` gekennzeichnet und nicht als identisch ausgegeben. Einzelheiten mit Referenz- und Neuberechnungswerten: [NUMERICAL_VARIATION.csv](NUMERICAL_VARIATION.csv).

**Technische Korrektur:** Die explorativen GLS-Modelle speichern nun die aufgelöste Formel im Modellaufruf. Damit kann `emmeans` innerhalb seines eigenen Namensraums die für die Freiheitsgradapproximation erforderlichen Modelle erneut schätzen. Der ursprüngliche Aufruf mit dem nur lokal gültigen Namen `form` war nach der Zusammenführung nicht auflösbar. Modellformel, Koeffizienten, Kovarianzstruktur und Inferenzmethode wurden nicht geändert. Die 40 explorativen Tests stimmen innerhalb der strengen numerischen Toleranz mit den Referenzdateien überein.

Details: [RESULT_COMPARISON.csv](RESULT_COMPARISON.csv). Laufzeitumgebung: [sessionInfo.txt](sessionInfo.txt), [package_versions.csv](package_versions.csv). Die Paketversionen sind eine Dokumentation des geprüften Laufs, kein automatischer Paket-Lock.

## Grenzen der Prüfung

Die Eingabedaten wurden unverändert verwendet. Diese Prüfung bestätigt Rechenreproduktion und technische Vollständigkeit. Sie klärt keine offenen Autorenfragen, validiert nicht die vorgelagerte Rohdatenbereinigung und stellt keine wissenschaftliche Freigabe dar. Die v0.5-Texte und gesetzten Tabellen bleiben die maßgebliche Autorenfassung.

Die gespeicherten v0.5-Abbildungen werden mitgeliefert. Neu erzeugte Grafiken liegen separat im lokalen Ausgabeordner. Andere Grafikbibliotheken oder Ersatzschriften können das Erscheinungsbild leicht verändern. R gibt die üblichen `emmeans`-Hinweise bei Mittelwerten aus Modellen mit Interaktionen aus; diese wurden nicht als fehlgeschlagene Modellberechnungen gewertet. Die inferenzstatistische Interpretation bleibt die des Manuskripts.

## Umfang des Skripts

Die Berechnungen setzen bei `analysis_long.csv` und `source_List3.csv` an. Unabhängige frühere Export-/Kontrollskripte und alte Textgeneratoren werden nicht mitverteilt. Die vollständig berichtete 40-Test-Familie bleibt erhalten. Die außerhalb der Arbeit vorbereitete zusätzliche 13-Test-Familie wurde nicht aufgenommen.
