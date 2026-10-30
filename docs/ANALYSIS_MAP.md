# Analyseübersicht für Version 0.6

Alle Berechnungen stehen in [`R/GFREEPARK_analysis.R`](../R/GFREEPARK_analysis.R). Die nummerierten Überschriften sind zugleich navigierbare RStudio-Abschnitte. Jeder größere Block arbeitet in einem eigenen lokalen Namensraum, damit gleichnamige Hilfsvariablen nicht unbeabsichtigt andere Analysen verändern.

## Rechenweg

| Abschnitt | Berechnung | Lokaler Ergebnisordner |
|---|---|---|
| 00 | Parameter, Pakete, Dateiprüfung, neuer Ausgabeordner | `qa/` |
| 01 | Gemeinsame Skalen, Baseline, 54 ANCOVA-Endpunkte, LMM-Sensitivität, Imputation, Subgruppen, 32 Metabolite, CRF und Missingness | `01_ancova_metabolome/` |
| 02 | 54 MMRM-Endpunkte, 15 Verlaufsschätzer, primäre Sensitivitäten einschließlich MNAR und Leave-one-out, LEDD, MoCA, Responder | `02_longitudinal/` |
| 03 | Fünf explorative Endpunkte; Modelle A/B; 20 MMRM-Kontraste und 20 Interaktionen, gemeinsame BH-/Holm-Korrektur, HC3 und Einfluss | `03_exploratory/` |
| 04 | Ergänzende Einflussdiagnostik zum TUG-Subgruppenschätzer | `03_exploratory/` |
| 05 | Alle Manuskript- und Supplement-Abbildungen | `figures/` |
| 05.6 | Neuberechnete LEDD-/MoCA-Werte als LuaLaTeX-Makros mit voller Präzision in Kommentaren | `latex/numeric_results.tex` |
| 06 | Paketversionen, Input-Prüfsummen und Output-Verzeichnis | `qa/` |

Die ANCOVA- und Random-intercept-Berechnungen in Abschnitt 01 sind Vergleichs- und Sensitivitätsanalysen. Die Hauptauswertung des Manuskripts steht in Abschnitt 02. Die Bezeichnungen `T2_...` und `T4_...` in einigen CSV-Dateien sind interne Ergebnisnamen und **keine aktuelle Tabellennummerierung**; die verbindliche Zuordnung steht hier.

## Tabellen im Manuskript

| Tabelle | Thema | Ergebnisdatei(en) |
|---|---|---|
| 1 | Baseline | `01_ancova_metabolome/T1_baseline.csv` |
| 2 | Primäre und sekundäre MMRM-Ergebnisse | `02_longitudinal/MMRM_summary.csv` |
| 3 | Sensitivitätsanalysen | `02_longitudinal/primary_sensitivity.csv`; ANCOVA- und Rangvergleich in `01_ancova_metabolome/` |
| 4 | Responder | `02_longitudinal/responders.csv` |
| 5 | LEDD und dokumentierte CRF-Ereignisse | `02_longitudinal/LEDD_course.csv`, `01_ancova_metabolome/T_clinical_events.csv` |
| 6 | Explorative TUG-Ergebnisse | `03_exploratory/03_new_MMRM_all.csv`, `04_interactions_all.csv`, `05_stratum_estimates_nominal_CI.csv` |

## Tabellen im Supplement

| Tabelle | Thema | Ergebnisdatei(en) |
|---|---|---|
| S1 | MMRM nach Besuch, Mittelwert und gemeinsamer Test | `02_longitudinal/MMRM_visit_contrasts.csv`, `MMRM_summary.csv` |
| S2 | Veränderung pro Jahr | `02_longitudinal/slopes_per_year.csv` |
| S3 | LEDD-bedingte Motorikassoziationen | `02_longitudinal/LEDD_conditional.csv` |
| S4 | MoCA und Deckeneffekt | `02_longitudinal/MoCA_ceiling.csv` |
| S5 | Responder im Detail | `02_longitudinal/responders.csv` |
| S6 | Weitere explorative MMRM-Endpunkte | `02_longitudinal/MMRM_summary.csv` |
| S7 | NMR-Metabolom, drei Vergleichsarten | `01_ancova_metabolome/T4_metabolome_log2_ANCOVA.csv` |
| S8 | MMRM-Korrelationen und Modellvergleich | `02_longitudinal/primary_UN_correlations.csv`, `primary_sensitivity.csv` |
| S9 | Sämtliche 20 explorativen MMRM-Kontraste | `03_exploratory/03_new_MMRM_all.csv` |
| S10 | Sämtliche 20 explorativen Interaktionstests | `03_exploratory/04_interactions_all.csv` |
| S11 | Strata und Baselinequartile | `03_exploratory/05_stratum_estimates_nominal_CI.csv` |
| S12 | HC3 und Einflussdiagnostik | `03_exploratory/06_HC3_robustness.csv`, `07_leave_one_out.csv`, `13_TUG_subgroup_influence.csv` |

## Abbildungen

| Skriptabschnitt | Abbildungen | Thema |
|---|---|---|
| 05.1 | 1 | Kohortenfluss und dokumentierte Besuchszahlen |
| 05.2 | 2–5, S1, S4, S5 | MMRM, Verläufe, LEDD, Responder, Residuen und MoCA |
| 05.3 | 6 | NMR-Metabolom und Formiat |
| 05.4 | S2, S3 | ANCOVA-Subgruppen und beobachtete Verläufe |
| 05.5 | 7, S6, S7 | Post-hoc-Strata, LEDD-Modellvarianten und Diagnostik |

## Unverändert übernommene Analyseentscheidungen

Die Zusammenführung verändert keine Endpunkte, Hypothesenfamilien, Kontraste, Ausschlüsse, Imputationsregeln oder Startwerte der Zufallszahlengenerierung. Die in der Vorlage verwendeten Seeds bleiben erhalten. Die MMRM-Strukturen werden in der Reihenfolge UN, HCS, HAR1 und CS versucht. Die zusätzliche Familie der 40 explorativen Tests bleibt vollständig.

Offene Fragen etwa zur Geschlechtskodierung, Besuchszuordnung, Einheit einzelner Gangparameter und NMR-QC sind nicht durch die technische Bereinigung entschieden. Die Angaben im Manuskript und die AQ-Liste bleiben maßgeblich. Die CRF-Zusammenfassung berichtet die vorhandenen Flags und adjudiziert keine klinischen Ereignisse.

## Zahlenübergabe in Version 0.6

Abschnitt 05.6 liest die neu berechneten Dateien `LEDD_conditional.csv` und `MoCA_education_sensitivity.csv`. Er schreibt 20 LaTeX-Makros für Effektschätzer, Konfidenzgrenzen und p-Werte. Die vier entsprechenden Zellen in Tabelle S3 und der Bildungsjahre-adjustierte MoCA-Satz nutzen die Makros direkt. Vollpräzise Werte stehen als Kommentare neben den auf die Darstellungspräzision gerundeten Makros. Die Exportdatei kann damit ohne abgetippte Zahlen geprüft und erneuert werden.

Die Abweichungen vom Ausgangsstand sind in `verification/NUMERICAL_VARIATION.csv` dokumentiert. Die Simulation der näherungsweisen Freiheitsgrade bleibt unverändert. Der R-Code enthält die fachliche Gliederung und die direkt ausführbaren Berechnungen.
