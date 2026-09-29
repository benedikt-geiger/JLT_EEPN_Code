# Neues MATLAB-Simulationssetup

## Status

MATLAB ist als Implementierungssprache vereinbart. Dieser Ordner enthält
zunächst den Aufbauplan; ausführbare neue Simulationen folgen mit M1.
Vorhandene Skripte und Notebooks in `../KnowledgeDataBase` sind Referenzen.

## Vorgesehene Struktur

Die folgenden Verzeichnisse werden bei Implementierung der jeweiligen Module
angelegt:

```text
Code/
  +eepn/          Wiederverwendbare Modell-, Empfänger- und Statistikfunktionen
  configs/        Benannte Parametersätze mit Einheiten und Quellen
  experiments/    Einstiegspunkte für einzelne Forschungsfragen
  tests/          Physikalische Grenzfälle und mathematische Konsistenzprüfungen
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

## Erster Referenzfall

Als Startpunkt bieten sich die Parameter aus `Tex_Code/tex_files/02_system_model.tex`
und ECOC26 an: 130 GBd, 2 Samples/Symbol, RRC-Roll-off 0.01, 2850 km,
23 ps/(nm km), 1550 nm und 115 kHz LO-Linienbreite. Die Modulation ist im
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
