# TODO

- **BPS/Tx_symbols-Nutzung nachprüfen:** Wann genau werden `Tx_symbols` in
  der Blind-Phase-Search-Kette (`private/blind_phase_search.m`, `CPR.m`s
  `'blind'`-Modus, `private/resolve_phase_ambiguity.m`) tatsächlich
  genutzt? Aktueller Stand laut Code: `blind_phase_search.m` selbst nutzt
  `Tx_symbols` gar nicht; `CPR.m`s `'blind'`-Fall reicht `Tx_symbols` nur
  optional an `resolve_phase_ambiguity.m` durch, das sie *einmalig* zur
  Auflösung der π/2-Rotationsmehrdeutigkeit verwendet (4 Kandidatenwinkel,
  bester wird per kleinstem quadratischem Fehler gegen die volle
  `Tx_symbols`-Folge gewählt), nicht zum fortlaufenden Tracking.
  Gegenprüfen, ob das für alle Aufrufer (`CPR.m`, `full_compensation.m`s
  `'blind'`-Fall, `timing_recovery.m`s `'blind'`-Fall über
  `private/estimate_blind_timing_slope_symbolsync.m`) tatsächlich so
  bleibt und nirgends implizit mehr Tx-Wissen einfließt, als beabsichtigt.
