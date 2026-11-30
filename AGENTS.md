# Agent instructions: MATLAB code (Code/)

These rules apply to every change in `Code/` (Claude and Codex). Notation in comments and plot labels follows
`../Tex_Code/AGENTS.md` and `../Tex_Code/notation.tex`; the MATLAB names stay as they are (mapping there, e.g.
`cfg.CD_memory` is the paper's `N`).

## Structure

| Folder | Content |
|---|---|
| `*.m` (top level) | signal chain, receivers, model power (`generate_received_symbols`, `CPR`, `timing_recovery`, `calculate_*`, ...) |
| `private/` | internal helpers of the top-level functions (not reachable from `+eepn` or the scripts) |
| `+eepn/+theory` | model, deterministic: Gram matrices, eigenvalues, polynomial basis, ACF/PSD theory, residual phase |
| `+eepn/+dist` | distributions from eigenvalues: characteristic function -> PDF -> CCDF, compound CCDF, quantiles, Monte Carlo of the quadratic form |
| `+eepn/+stats` | evaluation of simulated samples: exceedance counts, percentiles over runs, ACF estimate, Welch PSD |
| `+eepn/+io` | file output (`write_csv`) |
| `+eepn/+rx` | receiver chains of the realization (blind CPR, blind compensation of higher order, hard decision) |
| `+eepn/+sim` | Monte Carlo replications that combine the building blocks |
| `Paper_Figures/` | scripts of the paper figures, the only copy (`Paper_Figures/README.md` maps figure -> script) |
| `experiments/` | entry points for single research questions |
| `tests/` | `matlab.unittest` tests of `+eepn`: `runtests('tests')` |
| `configs/` | parameter sets: `system_config` (physical system), `paper_receiver_config` (pulse shaping and genie-aided receivers of the paper figures), `timing_recovery_preset`; a config never calls another config; the script calls them one after another (`cfg = system_config('Terrestrial'); cfg = paper_receiver_config(cfg);`) |

Call shared functions with the full name, e.g. `eepn.theory.gram_matrix('CPR', N)`. `addpath('..')` at the top of a
script in `Paper_Figures/` or `experiments/` puts `Code/` (and thus `+eepn`) on the path.

## Rules (mandatory)

1. **No local functions in scripts.** A helper goes into `+eepn`, or is written inline if it is only a few lines and
   used once. Exceptions: test files (`matlab.unittest` needs local functions) and small subfunctions inside a
   `+eepn` function file that only that file uses.
2. **Search before you write.** Before adding a helper, search `+eepn` and the top-level functions; reuse or extend an
   existing function instead of adding a variant. Never copy a function into a script.
3. **Choose the namespace by what the function does**, not by which script uses it (table above). Name it after the
   quantity it computes (`block_gram_matrix`, `count_exceedances`), not after the script or a generic verb.
4. **No copies of scripts.** A script lives in exactly one folder; paper scripts only in `Paper_Figures/`.
5. **Tests.** Every new `+eepn` function gets a test in `tests/` (closed forms or simple distributions as reference).
   Receiver chains (`+rx`) and replications (`+sim`) are checked by a smoke run of the scripts that call them.
6. **Changing a shared function** changes every caller: run `runtests('tests')` and smoke runs of the affected
   scripts (find them with a search for the function name), and report any changed output.
7. **Style of the project:** `snake_case`; H1 line `%FUNCTION_NAME Short description`, then the call syntax, the
   meaning of the inputs and outputs, and the paper section or symbol; errors with an identifier
   (`error('eepn:<namespace>:<what>', ...)`).
8. **Quantity names as in the paper**, also in code: headers, H1 lines, comments, prints and plot labels use the
   fixed names of `../Tex_Code/notation.tex` ("Names of error and power quantities"), e.g. EEPN distortion power
   sigma2_EEPN,l (never "instantaneous") vs. instantaneous EEPN error power |e_l|^2. Trace the code and the paper
   caption before naming what a script computes.
9. **Scripts write nothing by default:** `save_results = false` at the top. Set it to `true` by hand only to
   overwrite exported data, and back to `false` afterwards. No environment variables (`getenv`).

## Paper scripts (Paper_Figures/)

Every paper script has the same blocks; the reference implementations are
`compare_compensation_schemes_deep_tail.m` (simulation) and `export_satterthwaite_awgn_for_paper.m` (theory); all
scripts in `Paper_Figures/` follow it.

```matlab
%SCRIPT_NAME Figure (label) and what is exported, 3-6 lines.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters        plain variables, cfg settings, out_dir; a run profile (smoke/production) as one variable
%% Theory            few lines of eepn.theory / eepn.dist calls (only if the script has theory)
%% Simulation        few lines of eepn.sim / eepn.stats calls (only if the script simulates), at most a short summary print
%% Quick look        plain figure/plot/semilogy of the curves of the TikZ figure, no styling effort
%% Export            if save_results: eepn.io.write_csv for each file, then eepn.io.write_run_info
```

- Scientific and technical steps (grids, bootstrap, pooling, distributions, parallel pool) are functions in `+eepn`
  whose names say what they compute; the script reads like the description in the paper.
- No diagnostic tables, sanity asserts or timing prints in the scripts: mathematical checks are tests in `tests/`.
- Every export writes `run_info_<script>.json` (`eepn.io.write_run_info`): script, git commit and uncommitted files,
  date, MATLAB version, the parameter struct of the script, the small cfg fields and the list of written files.
  Export with committed code, so that the commit in the file describes the code exactly.
- Compensation cases are named in the script, never hard-wired in a function: `schemes = {'LOPC', 'CPR', 'TR', 'AF8'}`
  (paper Tab. II, `AF<P>` = order P; `eepn.theory.compensation_order` is the only translation to P) and
  `modes = {'genie'}` (`'genie' | 'data_aided' | 'blind'`). Theory and model curves depend only on the scheme, the
  simulation on scheme and mode (`eepn.rx.compensate`, `eepn.theory.model_distortion_power`); LO-PC is genie-aided only.

## Coding Guidelines – Human-Readable Code

Das Ziel sollte Human-Readable Code statt lediglich Functional Code sein.

### Konkrete Best Practices

| Prinzip | Empfehlung |
|---|---|
| KISS – Keep it simple | Die einfachste funktionierende Lösung bevorzugen |
| YAGNI – You aren't gonna need it | Keine Funktionalität für hypothetische Anforderungen |
| Naming | Fachlich aussagekräftige Variablen- und Funktionsnamen |
| Single Responsibility | Jede Funktion hat eine klar erkennbare Aufgabe |
| Explicit over implicit | Verständliche Logik statt cleverer Kurzschreibweisen |
| Early Returns | Tiefe Verschachtelungen vermeiden |
| Domain-driven Naming | Begriffe aus dem fachlichen Kontext verwenden |
| Meaningful Comments | Das Warum erklären, nicht das Was |
| Consistency | Bestehenden Codestil des Projekts übernehmen |
| Pragmatic DRY | Wiederholungen vermeiden, aber nicht zwanghaft abstrahieren |

Schreibe Code so, wie ihn ein erfahrener, pragmatischer Softwareentwickler für ein langfristig wartbares Projekt
schreiben würde.

Priorisiere Lesbarkeit, Verständlichkeit und Wartbarkeit vor Kompaktheit, Cleverness und unnötiger Generalisierung.

**Regeln:**

- Verwende sprechende, fachlich aussagekräftige Namen.
- Vermeide generische Namen wie data, item, result, handler und manager, sofern präzisere Namen sinnvoll sind.
- Bevorzuge einfache und explizite Kontrollstrukturen.
- Vermeide tiefe Verschachtelungen durch Guard Clauses und Early Returns.
- Erstelle keine unnötigen Klassen, Interfaces, Wrapper oder Abstraktionsschichten.
- Implementiere ausschließlich tatsächlich benötigte Funktionalität.
- Vermeide spekulative Erweiterbarkeit.
- Verwende Kommentare nur dort, wo sie einen fachlichen oder technischen Hintergrund erklären.
- Vermeide Kommentare, die lediglich den Code wiederholen.
- Zerlege komplexe Logik in zusammenhängende, sinnvoll benannte Funktionen, ohne den Code übermäßig zu fragmentieren.
- Orientiere dich an der bestehenden Architektur und dem Stil des Projekts.
- Verwende etablierte Standardbibliotheken statt unnötiger Eigenimplementierungen.
- Behandle Fehler gezielt und nachvollziehbar.
- Vermeide unnötige Abhängigkeiten.

**Qualitätskontrolle:**

Prüfe den Code vor der Ausgabe auf:

1. Unnötige Komplexität
2. Generische Benennungen
3. Überflüssige Abstraktionen
4. Redundante Kommentare
5. Verständlichkeit für andere Entwickler
6. Langfristige Wartbarkeit
7. Funktionale Korrektheit

Jede zusätzliche Komplexität muss durch eine konkrete Anforderung begründet sein.

Der Code soll auch nach sechs Monaten ohne Kenntnis des ursprünglichen Prompts verständlich sein.
