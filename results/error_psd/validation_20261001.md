# EEPN PSD validation run, 1 October 2026

Experiment: `Code/experiments/compare_error_and_higher_order_PSD.m`.
Derivation: `Code/Derivations/error_psd_derivations.tex` and its compiled PDF.

## Recorded configuration

- MATLAB R2025b Update 5; Terrestrial preset, 130 GBd, 115 kHz linewidth.
- `N_CD = 7309` phase samples (`cfg.CD_memory = 7308` increments).
- Four independent phase paths, each with 2,000,000 symbols; one physical 16QAM link realization.
- LO-PC, ideal CPR, ideal timing recovery, and ideal polynomial compensation through P=3.
- Noise-free link; raw squared errors, with no time averaging.
- Two-sided Welch PSD per Hz, record mean removed, Kaiser(12), 219,270-sample segments, 50% overlap, 262,144 frequency bins.
- Run options: `struct('mode','full','physical_higher_order',true)`; seed 71.

## Checks

- MATLAB static analyzer: no findings.
- Exact covariance versus independent dense small-window construction: maximum relative error 8.62e-14.
- Increment-filter/window alignment: maximum absolute error 4.38e-16.
- Exact model PSD integral versus theoretical variance: maximum relative error 6.06e-16.
- Orthogonal-mode energy and independently fitted polynomial residual identities passed.
- No material negative theoretical spectra or model powers.
- One finite-record Welch integral differed from the unweighted time variance by 20.94% (run 3, squared mode p=2); all other comparisons were below 20%. Welch segment/window weighting is not the unweighted-record Parseval identity. The discrepancy is reported rather than hidden.

| Scheme | Model mean vs ensemble theory | Model variance vs ensemble theory | Physical mean vs model on same phase path |
|---|---:|---:|---:|
| LO-PC | +2.912% | +1.023% | -0.774% |
| CPR, P=0 | +4.137% | +4.293% | -0.818% |
| TR, P=1 | +0.610% | -1.859% | +0.691% |
| Residual, P=3 | -0.920% | -4.256% | +1.836% |

The physical complex error is spectrally colored. Conditional iid TGN predicts a white complex error, so this approximation does not reproduce that observable. The physical squared-error spectrum follows the low-frequency phase-power structure much more closely. A single physical realization is not a confidence interval or a claim of exact agreement.

## Files

- `normalized_shape_comparison.png`: direct shape comparison with phase and timing references.
- `model_power_psd.png`: exact power covariance transforms versus Monte Carlo.
- `higher_order_modes_psd.png`: signed polynomial coefficients versus their squares.
- `error_and_raw_power_psd.png`: physical and TGN error and squared-error PSDs.
- `error_psd_results.mat`: complete spectra, options, theoretical covariances, checks and summary.
- `summary.csv`: per-realization means, variances, spectral integrals and omitted DC-line weights.

These result filenames are overwritten by later runs; this dated note describes the recorded validation above.

## Document checks

The seven-page standalone derivation was compiled twice with the installed MiKTeX compiler and visually inspected. There were no unresolved references or overfull boxes. The Codex built-in compiler failed before source processing with `Unable to find standard directories for platform`; the source editor was retained and the separately compiled PDF was opened.

The full manuscript was built on a separate temporary copy using pdflatex, bibtex, pdflatex, pdflatex. The notation additions compiled without overflow or unresolved references. Existing bibliography duplicate-field and manuscript layout/math warnings were left unchanged. The temporary copy was removed after checking it.

The only existing project source changed for this task was `Tex_Code/notation.tex`, which received the explicitly scoped new spectral definitions. Existing simulations and manuscript derivations were preserved.
