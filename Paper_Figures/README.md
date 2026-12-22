# Paper figures: which code produces which figure

Paper: `eepn_jlt_shared` (state 2026-12-13), figures in the order of `paper.tex`.
This folder is the only home of the paper scripts (no copies in `../experiments/`). Shared functions live in the
namespace `../+eepn/`; `addpath('..')` at the top of each script makes it available. Run the scripts from this folder.
All scripts write nothing by default; set `save_results = true` at the top of the script only for a deliberate export
(no environment variables). The export folder is `eepn_jlt_shared/data/<name>`, the folder the TikZ file reads
(`eepn.io.export_folder`, since 2026-12-18; before: `Tex_Code/data`, copied by hand; test profiles write to the temp folder), and every export writes `run_info_<script>.json`. Data files follow the scheme names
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
| 12 | `fig:instantaneous:eigenvalues` | `tikz/eigenvalues.tex` | `data/eigenvalues/` | `export_eigenvalues_for_paper.m` (LOPC, CPR, TR, AF8; files `AF8_*` after re-export) | final data |
| 13 | `fig:instantaneous:ccdf` | `tikz/ccdf_distortion_power.tex` | `data/ccdf_distortion_power/` | `compare_compensation_schemes_deep_tail.m` (modes genie, blind; moving-variance window 1000) | production 2026-12-09 (200 x 1e6 symbols, P = 8) with the former `tmp_production_fig13.m` = this script with the settings now in it; files renamed by hand `AF8_*` -> `AF_*`, `*_simulation_blind` -> `*_blind`. Next production run writes `AF8_*`, then switch the tikz case `AF` to `AF8` |
| 14 | `fig:instantaneous:error_power` | `tikz/ccdf_error_power.tex` | `data/ccdf_error_power/` | `export_error_power_ccdf_for_paper.m` (theory always, simulation with `run_simulation = true`) | theory final (P = 8); simulation placeholder from `Tex_Code/data/blocklength/` (shaped only, no P = 8) |
| 8 | `fig:mitigation:window` | `tikz/realization_window.tex` (scratch `eepn_jlt_scratch_figures_realization`) | `data/realization_estimation_window/` | `export_estimation_window_for_paper.m` (AF1, AF2, AF4, AF8 data-aided, no AWGN, N_est = 128..8192) | production 2026-12-01 (6 x 2^18 symbols); replaces the Codex PNG |
| 9 | `fig:mitigation:order` | `tikz/realization_order.tex` (same scratch) | `data/realization_order_limit/` | `export_order_limit_for_paper.m` (AF1..AF30, genie, data-aided, blind 1 and 2 feedback rounds, AWGN 13.3 dB, N_est = 512) | production 2026-12-01 (6 x 2^18 symbols); replaces the Codex PNG |

Fig. 8/9 use the 'components' realization of `full_compensation.m` (`cfg.full_compensation_realization`, set in
`configs/realization_receiver_config.m`), which is the Codex higher-order study (`ho_engine.m`) moved into `Code/`
(bit-exact against its cached results). Fig. 19 (`smoke_realization_block_snr.m`, `long_realization_block_snr.m`) uses the
same realization from now on; its exported data are still from the former one and need a re-run.
Since 2026-12-07 this realization also covers the timing recovery (P = 1): `eepn.rx.compensate` routes 'TR' to
`full_compensation.m` when the 'components' realization is set, and `smoke_tr_feedforward_tracking.m` (Fig. 10/11)
uses it with the ideal low-pass `cfg.full_compensation_cutoff_hz` (also genie-aided). The exported data of Fig. 10,
11 and 19 still come from `timing_recovery.m` (N_est = 450, hop 225) and need a re-run.

## Main text

Numbers from `eepn_jlt_shared/paper.aux` (build of 2026-12-13); all figures are included via `\tikzfig{<name>}` from `tikz/<name>.tex`.

| # | Label | tikz | Data | Script |
|---|---|---|---|---|
| 1 | `fig:system_model` | `EEPN_system_Model` | -- | none (block diagram) |
| 2 | `fig:FDPN_projection` | `FDPN_chain` | -- | none (analytic, illustrative) |
| 3 | `fig:phase_examples` | `phase_examples` | `data/phase_examples/` | `export_phase_examples_for_paper.m` |
| 4 | `fig:PSD_Phase_Order` | `order_psd` | `data/order_psd/` | `export_order_psd_for_paper.m` |
| 5 | `fig:share:EEPN_distortion_power` | `share_EEPN_distortion_power` | -- | none (closed-form shares) |
| 6 | `fig:FDPE:link_map` | `link_parameter_map` | -- | none found |
| 7 | `fig:TGN:sliding_window` | `sliding_window` | `data/sliding_window/` | `export_sliding_window_for_paper.m` |
| 8 | `fig:mitigation:window` | `realization_window` | `data/realization_estimation_window/` | `export_estimation_window_for_paper.m` |
| 9 | `fig:mitigation:order` | `realization_order` | `data/realization_order_limit/` | `export_order_limit_for_paper.m` |
| 10 | `fig:realization:jitter_psd` | `realization_jitter_psd` | `data/realization/tr_ff*/` | `smoke_tr_feedforward_tracking.m` |
| 11 | `fig:realization:tracking` | `realization_tracking` | `data/realization/tracking_theory_snr.csv`, `tr_snr_awgn_blind.csv` | theory: `export_realization_theory_for_paper.m` (mean, no coarse grid; `tracking_theory.csv`, while the tikz reads `tracking_theory_snr.csv`, source of that file unknown); markers: blind feed-forward realization (`tr_ff_long_awgn*/`) |
| 12 | `fig:instantaneous:eigenvalues` | `eigenvalues` | `data/eigenvalues/` | `export_eigenvalues_for_paper.m` |
| 13 | `fig:instantaneous:ccdf` | `ccdf_distortion_power` | `data/ccdf_distortion_power/` | `compare_compensation_schemes_deep_tail.m` (production profile; see the status table above) |
| 14 | `fig:instantaneous:error_power` | `ccdf_error_power` | `data/ccdf_error_power/` | `export_error_power_ccdf_for_paper.m` (`compare_error_power_compound.m` plots directly) |
| 15 | `fig:instantaneous:acf` | `error_power_acf` | `data/error_power_acf/` | `export_error_power_acf_for_paper.m` |
| 16 | `fig:statistics:psd` | `error_power_psd` | `data/error_power_acf/` | `export_error_power_acf_for_paper.m` |
| 17 | `fig:block:ccdf` | `block_ccdf` | `data/blocklength/`, `data/blocklength_sim/` | `export_blocklength_for_paper.m` (N' = 52) + `export_blocklength_compound_for_paper.m` |
| 18 | `fig:block:awgn` | `block_awgn_pdf` | `data/awgn_pdf/` | `plot_awgn_combination_pdf.m` (N' = 52) |
| 19 | `fig:realization:block_snr` | `realization_block_snr` | `data/realization/block_snr_*.csv`, `block_snr_sim/` | theory: `export_realization_theory_for_paper.m` (N' = 52); markers: `smoke_realization_block_snr.m`, `long_realization_block_snr.m` |
| 20 | `fig:block:satt` | `block_satterthwaite` | `data/blocklength/` | `export_satterthwaite_awgn_for_paper.m` (N' = 52), then `plot_satterthwaite_figures.m` |
| 21 | `fig:block:snr_loss` | `block_snr_loss` | `data/snr_loss/` | `export_snr_loss_for_paper.m` (N' = 52, P = 8: N' = 104) |

## Commented out in the paper

| Label | File in paper | Data | Script |
|---|---|---|---|
| `fig:TGN:weight_power` | `tikz/weight_power.tex` | `data/weight_power/` | `export_weight_power_for_paper.m` |
| `fig:block:satt_awgn` | `tikz/block_satterthwaite_awgn.tex` | `data/blocklength/` | as #20 |

## Not included in the paper

`figures/` in `eepn_jlt_shared` also holds PNGs that no `\includegraphics` uses: `AKF_Instantaneous.png`,
`CCDF_Instantaneous.png`, `Equivalente_Blocklänge.png`, `Mean_Variance_EEPN_Distortion_Power.png`,
`EEPN_AWGN_Kombi_Faltung.png`, `compensation/SNR_Timing_Recovery_Bandwidth.png`. Their scripts are not copied here.
