# Neues MATLAB-Simulationssetup

## Status

MATLAB ist als Implementierungssprache vereinbart. Vorhandene Skripte und
Notebooks in `../KnowledgeDataBase` sind Referenzen. Regeln für neuen Code
stehen in `AGENTS.md` (gelten für Claude und Codex).

## Struktur

```text
Code/
  *.m             Signalkette, Empfänger und Modellleistung (calculate_*, CPR, timing_recovery, ...)
  private/        Interne Hilfsfunktionen der Top-Level-Funktionen
  +eepn/          Gemeinsame Funktionen der Skripte (Aufruf eepn.<ordner>.<funktion>)
    +theory/      Modell, deterministisch: Gram-Matrizen, Eigenwerte, Polynom-Basis, ACF/PSD-Theorie
    +dist/        Verteilungen aus Eigenwerten: CF -> PDF -> CCDF, Compound-CCDF, Quantile
    +stats/       Auswertung simulierter Samples: Überschreitungen, Perzentile, ACF-Schätzung, Welch
    +io/          Dateien schreiben
    +rx/          Empfängerketten der Realisierung (blinde CPR, blinde Kompensation höherer Ordnung)
    +sim/         Monte-Carlo-Replikationen, die die Bausteine kombinieren
  Paper_Figures/  Skripte der Paper-Abbildungen (einzige Version, siehe Paper_Figures/README.md)
  experiments/    Einstiegspunkte für einzelne Forschungsfragen
  configs/        Benannte Parametersätze mit Einheiten und Quellen
  tests/          matlab.unittest-Tests der +eepn-Funktionen: runtests('tests')
  results/        Laufbezogene Daten, Parameter und Metadaten
```

Modelle, Auswertung und Abbildungserzeugung sollen getrennte Funktionen sein.
Experimente erhalten ihre Parameter explizit; sie hängen nicht von einem
vorbereiteten MATLAB-Workspace oder ausgeführten Notebook-Zellen ab.
Keine pauschale Übernahme aller historischen Hilfsfunktionen in den Suchpfad.

## Drei Vergleichsebenen

1. **Vollständige Signalkette:** Symbole, Pulsformung, CD, LO-Phasenrauschen,
   CDC, Matched Filter, Abtastung und auswählbarer Empfänger.
2. **TGN-Modell:** Aus derselben LO-Phasenrealisierung berechnete zeitabhängige
   Modellleistung; separat davon die optionale Erzeugung gestörter Symbole.
3. **Statistische Referenz:** Quadratische Formen und Eigenwerte für das
   diskrete Modell; numerische Verteilungsauswertung und klar gekennzeichnete
   Approximationen.

Für zeitliche Vergleiche verwenden Signalkette und TGN denselben Phasenpfad.
Für Monte-Carlo-Unsicherheiten werden unabhängige Läufe verwendet.

## Leistungsgrößen eindeutig benennen

| Größe | Bedeutung |
| --- | --- |
| `modelPower` | Momentane bedingte EEPN-Leistung des TGN-Modells aus dem residualen Phasenfehler |
| `errorPower` | Realisierte Fehlerleistung `abs(rxSymbols - txSymbols).^2` nach festgelegter Ausrichtung und Kompensation |
| `blockModelPower` | Mittel von `modelPower` über eine angegebene Zahl von Symbolen |
| `blockErrorPower` | Mittel von `errorPower` über exakt dasselbe Auswertefenster |

Eine Verteilung von `modelPower` darf nicht ohne Prüfung mit einer Verteilung
von `errorPower` gleichgesetzt werden. Auch ihre Blockmittel müssen getrennt
verglichen werden. Zusätzliches Rauschen muss sowohl bei der Modellvarianz
als auch bei der realisierten Fehlerleistung mit der passenden Definition
berücksichtigt werden.

## Konventionen vor Implementierung festhalten

- Physikalische Parameter intern in SI-Einheiten; Quellenwerte und Umrechnung
  in der Konfiguration dokumentieren.
- Symbolrate, Samples pro Symbol und jeweilige Abtastrate explizit führen.
- Wiener-Inkrementvarianz pro Sample: `2*pi*linewidthHz/sampleRateHz`.
  Im symbolratigen Modell ist die Abtastrate die Symbolrate.
- Physikalische CD-Memory, diskretisierte Anzahl von Intervallen und Anzahl
  von Phasenstützstellen unterscheiden. Rundung und gerade/ungerade Fenster
  werden explizit definiert.
- Für die mittlere quadratische Phasenabweichung durch die Zahl der
  Fensterstützstellen teilen. Die Normalisierung darf nicht unbemerkt durch
  den Default einer Stichprobenvarianz verändert werden.
- Faserlänge, CD-Fenster, CPR-Fenster und Auswerteblock erhalten verschiedene
  Parameternamen.
- Randbereiche und Einschwingvorgänge ausschließen; keine künstlich
  aufgefüllten Randwerte in die Statistik aufnehmen.
- Symbolleistung anhand der Konstellation normalisieren. Zufallsstarts,
  Generator, MATLAB-Version und vollständige Konfiguration mit Ergebnissen
  speichern.
- CCDF bedeutet `P(Power > threshold)`; Auswertefenster, Schrittweite und
  Anzahl unabhängiger Läufe mitführen. Überlappende Fenster nicht als
  unabhängige Stichproben für Unsicherheitsangaben zählen.

## Systemparameter-Configs (`configs/system_config.m`)

Die physikalischen Systemparameter (Symbolrate, LO-Linienbreite, akkumulierte
Dispersion, SNR) stehen an genau einer Stelle und werden von allen Skripten in
`experiments/` per Namen geladen:

```matlab
addpath('..'); addpath('../configs');
system_name = 'Terrestrial';           % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial'
cfg = system_config(system_name);      % cfg.snr = 1300 dB (rauschfrei, isoliert EEPN)
% cfg = system_config(system_name, 'UseSNR', true);   % simuliert das SNR_AWGN der Config
system_config('list');                 % Übersicht inkl. N_CD und S = Linienbreite*N_CD/R
```

Alle Configs haben 130 GBd. `fiber_length` wird aus der akkumulierten Dispersion
`D_F` und `D_cd = 23 ps/(nm km)` abgeleitet; `SNR_AWGN` wird gespeichert, aber
standardmäßig nicht simuliert (`cfg.snr = 1300`). Sequenzlänge, Modulation,
Pulsform und Empfängerparameter bleiben im jeweiligen Skript.

| Name | D_F (ns/nm) | Linienbreite | SNR_AWGN | N_CD (Symbole) | S = ν·N_CD/R |
| --- | --- | --- | --- | --- | --- |
| `ZR` | 2 | 500 kHz | 20 dB | 270 | 1.0e-3 |
| `ZRplus` (`'ZR+'`) | 40 | 150 kHz | 14 dB | 5414 | 6.2e-3 |
| `Submarine` | 200 | 10 kHz | 10 dB | 27068 | 2.1e-3 |
| `Terrestrial` (`'default'`) | 54 | 115 kHz | 13.3 dB | 7308 | 6.5e-3 |
| `legacy_2850km` | 65.55 (2850 km) | 115 kHz | – | 8872 | 7.9e-3 |

`legacy_2850km` ist keine Hauptconfig, sondern reproduziert die Ergebnisse, die
vor Einführung der Configs mit 2850 km entstanden sind. `init_parameter.m`
rundet `CD_memory` auf die nächste **gerade** Zahl (LO-PC-Eigenwerte, AKF-Theorie
und Fensterkonvention setzen gerades N_CD voraus); das betrifft nur ZR (271 → 270).
Ergebnisdateien tragen den Config-Namen im Dateinamen bzw. in `cfg.system_name`.
Hinweis: Empfängerparameter wie `compensation_filter_taps = 60`,
`CPR_window_length = 500` oder die AKF-Längen sind auf N_CD ≈ 8872 getunt und
müssen für ZR (N_CD = 270) bzw. Submarine (N_CD = 27068) ggf. neu bestimmt werden.
`experiments/test_system_config.m` prüft die Configs (Sekunden).

## Erster Referenzfall

Als Startpunkt bieten sich die Parameter aus `Tex_Code/tex_files/02_system_model.tex`
und ECOC26 an: 130 GBd, 2 Samples/Symbol, RRC-Roll-off 0.01, 2850 km,
23 ps/(nm km), 1550 nm und 115 kHz LO-Linienbreite (= Config `legacy_2850km`;
die Default-Config `Terrestrial` nutzt 54 ns/nm ≈ 2348 km). Die Modulation ist im
aktuellen Systemmodelltext nicht eindeutig festgelegt und wird vor dem
Referenzlauf ausdrücklich ergänzt. Sequenzlänge, Pulsfilterlänge,
CPR-Fenster und Auswerteblock sind ebenfalls bewusst festzulegen.

Zuerst LO-PC und ideale CPR ohne zusätzliche Störungen reproduzieren.
Danach die momentane statistische Referenz aufbauen und erst anschließend
lange Blocklängen-Sweeps und praktische Empfänger hinzufügen.

## Relevante Vorlagen

- `../KnowledgeDataBase/EEPN_distortion_distribution_power/Temporal_Gaussian_Noise_Model_EEPN_Matlab.m`
- `../KnowledgeDataBase/BachelorStudi/Temporal_Gaussian_Noise_Model_EEPN_Python.ipynb`
- `../KnowledgeDataBase/BachelorStudi/block_length_test.ipynb`
- `../KnowledgeDataBase/BachelorStudi/PolynomialReconstruction.ipynb`
- `../KnowledgeDataBase/BachelorStudi/EEPN_Timing_Recovery_Bandwidth_Remake.ipynb`

Die Vorlagen sind noch nicht vollständig geprüft oder mit dem neuen Setup
reproduziert. Insbesondere Approximationsfehler im CCDF-Tail und der Aufwand
großer Eigenwertprobleme müssen vor Produktionsläufen quantifiziert werden.
