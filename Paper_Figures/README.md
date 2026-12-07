# Paper figures: which code produces which figure

Paper: `eepn_jlt_shared` (state 2026-11-25), figures in the order of `paper.tex`.
This folder is the only home of the paper scripts (no copies in `../experiments/`). Shared functions live in the
namespace `../+eepn/`; `addpath('..')` at the top of each script makes it available. Run the scripts from this folder.
All scripts write nothing by default; set `save_results = true` at the top of the script only for a deliberate export
(no environment variables). The export folder is `Tex_Code/data/<name>` (`eepn.io.export_folder`; test profiles write to
the temp folder), and every export writes `run_info_<script>.json`. Data files follow the scheme names
(`LOPC`, `CPR`, `TR`, `AF<P>`); the TikZ files that still read `LO_*`/`AF_*` must be switched when the data are re-exported.

Columns: **Label** = `\label` in `eepn_jlt_shared`; **File in paper** = `tikz/*.tex` or `figures/*.png` there;
**Data** = CSV folder in `eepn_jlt_shared/data/` (tikz figures) or `Tex_Code/data/` (PNG renders);
**Script** = MATLAB script in this folder.

## Rebuild in tikz (in progress, scratch `eepn_jlt_scratch_figures`, 2026-11-26)

All figures get a tikz source with one common style (`tikz/eepn_style.tex`): the four cases LO-PC, CPR (P = 0),
TR (P = 1), higher-order PC (P = 8) in KIT blue, green, orange, purple; the same axis box; powers normalized to the
mean EEPN distortion power of LO-PC. Fast builds include pre-built PDFs (`\tikzpdftrue` in `paper.tex`,
`figures/tikz_pdf/`); rebuild them with `pdflatex -shell-escape -jobname=paper "\def\buildtikzpdf{}\input{paper}"`.

| Fig. | Label | tikz | Data (scratch) | Script | Status |
|---|---|---|---|---|---|
| 7 | `fig:instantaneous:eigenvalues` | `tikz/eigenvalues.tex` | `data/eigenvalues/` | `export_eigenvalues_for_paper.m` (LOPC, CPR, TR, AF8; files `AF8_*` after re-export) | final data |
| 8 | `fig:instantaneous:ccdf` | `tikz/ccdf_distortion_power.tex` | `data/ccdf_instantaneous_power/` | `compare_compensation_schemes_deep_tail.m` | placeholder: data of 2026-10-01 with an older Terrestrial preset (N_CD = 8873) and P = 10. The script is set to P = 8 (scheme `AF8`, files `AF8_*.csv`); production run open, then switch the tikz case `AF` to `AF8` |
| 9 | `fig:instantaneous:error_power` | `tikz/ccdf_error_power.tex` | `data/ccdf_error_power/` | `export_error_power_ccdf_for_paper.m` (theory always, simulation with `run_simulation = true`) | theory final (P = 8); simulation placeholder from `Tex_Code/data/blocklength/` (shaped only, no P = 8) |
| 16 | `fig:mitigation:window` | `tikz/realization_window.tex` (scratch `eepn_jlt_scratch_figures_realization`) | `data/realization_estimation_window/` | `export_estimation_window_for_paper.m` (AF1, AF2, AF4, AF8 data-aided, no AWGN, N_est = 128..8192) | production 2026-12-01 (6 x 2^18 symbols); replaces the Codex PNG |
| 17 | `fig:mitigation:order` | `tikz/realization_order.tex` (same scratch) | `data/realization_order_limit/` | `export_order_limit_for_paper.m` (AF1..AF30, genie, data-aided, blind 1 and 2 feedback rounds, AWGN 13.3 dB, N_est = 512) | production 2026-12-01 (6 x 2^18 symbols); replaces the Codex PNG |

Fig. 16/17 use the 'components' realization of `full_compensation.m` (`cfg.full_compensation_realization`, set in
`configs/realization_receiver_config.m`), which is the Codex higher-order study (`ho_engine.m`) moved into `Code/`
(bit-exact against its cached results). Fig. 18 (`smoke_realization_block_snr.m`, `long_realization_block_snr.m`) uses the
same realization from now on; its exported data are still from the former one and need a re-run.
Since 2026-12-07 this realization also covers the timing recovery (P = 1): `eepn.rx.compensate` routes 'TR' to
`full_compensation.m` when the 'components' realization is set, and `smoke_tr_feedforward_tracking.m` (Fig. 15/16)
uses it with the ideal low-pass `cfg.full_compensation_cutoff_hz` (also genie-aided). The exported data of Fig. 15,
16 and 18 still come from `timing_recovery.m` (N_est = 450, hop 225) and need a re-run.

## Main text

| # | Label | File in paper | Data | Script |
|---|---|---|---|---|
| 1 | `fig:system_model` | `tikz/EEPN_system_model.tex` | -- | none (block diagram) |
| 2 | `fig:FDPN_projection` | `tikz/FDPN_projection.tex` | -- | none (analytic, illustrative phase path in the tikz) |
| 3 | `fig:phase_examples` | `figures/Phänomenologische_Beschreibung.png` | inline in `Tex_Code/tikz/phase_examples.tex` | none found (PNG render of the Tex_Code tikz) |
| 4 | `fig:PSD_Phase_Order` | `figures/PSD_Phase_Order.png` | `Tex_Code/data/order_psd/` | `export_order_psd_for_paper.m` (PNG render of `Tex_Code/tikz/order_psd.tex`; `order0_theory.csv` written separately, see tikz header) |
| 5 | `fig:share:EEPN_distortion_power` | inline pie chart in `03_EEPN_FDPE.tex` | -- | none (closed-form shares) |
| 6 | `fig:instantaneous:eigenvalues` | `figures/Instantaneous_Eigenvalues.png` | `Tex_Code/data/eigenvalues/` | `export_eigenvalues_for_paper.m` (PNG render of `Tex_Code/tikz/eigenvalues.tex`) |
| 7 | `fig:instantaneous:ccdf` | `tikz/ccdf_instantaneous_power_mean.tex` | `data/ccdf_instantaneous_power/` | `compare_compensation_schemes_deep_tail.m` (profile `production`) |
| 8 | `fig:instantaneous:error_power` | `figures/CCDF_error_power.png` | -- | `compare_error_power_compound.m` (plots directly; PNG to `tempdir`) |
| 9 | `fig:instantaneous:acf` | `tikz/error_power_acf.tex` | `data/error_power_acf/` | `export_error_power_acf_for_paper.m` |
| 10 | `fig:statistics:psd` | `tikz/error_power_psd.tex` | `data/error_power_acf/` | `export_error_power_acf_for_paper.m` |
| 11 | `fig:block:ccdf` | `figures/CCDF_Blocklänge.png` | `Tex_Code/data/blocklength/` | `export_blocklength_for_paper.m` + `export_blocklength_compound_for_paper.m` (PNG render of `Tex_Code/tikz/blocklength_ccdf_regimes.tex`) |
| 12 | `fig:block:awgn` | `figures/EEPN_AWGN_PDF.png` | -- | `plot_awgn_combination_pdf.m` (CSVs and PNG to `Tex_Code/data/awgn_pdf/`) |
| 13 | `fig:block:satt` | `figures/CCDF_Satterthwaite.png` | `Tex_Code/data/blocklength/` | `export_satterthwaite_awgn_for_paper.m` (CSV), then `plot_satterthwaite_figures.m` (PNG) |
| 14 | `fig:block:satt_awgn` | `figures/CCDF_Satterthwaite_AWGN.png` | `Tex_Code/data/blocklength/` | as #13 |
| 15 | `fig:realization:jitter_psd` | `tikz/realization_jitter_psd.tex` | `data/realization/tr_ff_smoke/` | `smoke_tr_feedforward_tracking.m` (export to `Tex_Code/data/realization/tr_ff/`) |
| 16 | `fig:realization:tracking` | `tikz/realization_tracking.tex` | `data/realization/tracking_theory.csv`, `tr_ff_smoke/`, `tr_ff_smoke_awgn/` | theory: `export_realization_theory_for_paper.m`; markers: `smoke_tr_feedforward_tracking.m` (`snr_dB = NaN` and `13.3`; folders `tr_ff/`, `tr_ff_awgn/`) |
| 17 | `fig:mitigation:window` | `figures/compensation/Compensation_window_size.png` | -- | Codex higher-order study (`plot_higher_order_study.m`); now `export_estimation_window_for_paper.m` (see above) |
| 18 | `fig:mitigation:order` | `figures/compensation/SNR_vs_Order.png` | -- | Codex higher-order study (`plot_order_limit.m`); now `export_order_limit_for_paper.m` (see above) |
| 19 | `fig:realization:block_snr` | `tikz/realization_block_snr.tex` | `data/realization/block_snr_*.csv`, `sim_smoke_v3/` | theory: `export_realization_theory_for_paper.m`; markers: `smoke_realization_block_snr.m` (export to `Tex_Code/data/realization/block_snr_simulation/`) |
| 20 | `fig:realization:fred_sf` | `figures/fred/TE_SF_LF_fraction.png`, `TE_SF_SNR.png` | -- | external (co-author Fred), not in `Code/` |

## Commented out in the paper

| Label | File in paper | Data | Script |
|---|---|---|---|
| `fig:TGN:weight_power` | `tikz/weight_power.tex` | `data/weight_power/` | `export_weight_power_for_paper.m` |

## Not included in the paper

`figures/` in `eepn_jlt_shared` also holds PNGs that no `\includegraphics` uses: `AKF_Instantaneous.png`,
`CCDF_Instantaneous.png`, `Equivalente_Blocklänge.png`, `Mean_Variance_EEPN_Distortion_Power.png`,
`EEPN_AWGN_Kombi_Faltung.png`, `compensation/SNR_Timing_Recovery_Bandwidth.png`. Their scripts are not copied here.
