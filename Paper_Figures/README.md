# Paper figures: which code produces which figure

Paper: `eepn_jlt_shared` (state 2026-12-22), figures in the order of `paper.tex`.
This folder is the only home of the paper scripts (no copies in `../experiments/`). Shared functions live in the
namespace `../+eepn/`; `addpath('..')` at the top of each script makes it available. Run the scripts from this folder.
All scripts write nothing by default; set `save_results = true` at the top of the script only for a deliberate export
(no environment variables). The export folder is `eepn_jlt_shared/data/<name>`, the folder the TikZ file reads
(`eepn.io.export_folder`, since 2026-12-18; before: `Tex_Code/data`, copied by hand; test profiles write to the temp folder), and every export writes `run_info_<script>.json`. Data files follow the scheme names
(`LOPC`, `CPR`, `TR`, `AF<P>`); the scripts of Fig. 12-16 write P = 8 as `AF`, as read by their TikZ files. `data/blocklength/` still
holds old `LO_*`/`AF_*` files, which no figure reads.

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
| 12 | `fig:instantaneous:eigenvalues` | `tikz/eigenvalues.tex` | `data/eigenvalues/` | `export_eigenvalues_for_paper.m` (LOPC, CPR, TR, AF8) | final data |
| 13 | `fig:instantaneous:ccdf` | `tikz/ccdf_distortion_power.tex` | `data/ccdf_distortion_power/` | `compare_compensation_schemes_deep_tail.m` (modes genie, blind; moving-variance window 1000) | production 2026-12-09 (200 x 1e6 symbols, P = 8) with the former `tmp_production_fig13.m` = this script with the settings now in it |
| 14 | `fig:instantaneous:error_power` | `tikz/ccdf_error_power.tex` | `data/ccdf_error_power/` | `export_error_power_ccdf_for_paper.m` | theory final (P = 8); simulation exported 2026-12-08 (200 x 1e6 symbols, shaped and uniform 64QAM), run from `eepn_jlt_scratch_fig14/code` with the settings of the production profile |
| 8 | `fig:mitigation:window` | `tikz/realization_window.tex` (scratch `eepn_jlt_scratch_figures_realization`) | `data/realization_estimation_window/` | `export_estimation_window_for_paper.m` (CPR, AF1, AF2, AF4, AF8 blind, no AWGN, N_est = 128..8192) | production 2026-12-07 (2^18 symbols; 30 realizations for P >= 1, 240 for CPR) |
| 9 | `fig:mitigation:order` | `tikz/realization_order.tex` (same scratch) | `data/realization_order_limit/` | `export_order_limit_for_paper.m` (CPR, AF1..AF16, genie, data-aided, blind with 1, 2 and 3 iterations, AWGN 13.3 dB, N_est = 512) | production 2026-12-22 (200 x 2^18 symbols), run from `eepn_jlt_scratch_fig9_fig15_rerun` and `eepn_jlt_scratch_fig9_iterations` with the settings of the production profile |

Fig. 8/9 use the 'components' realization of `full_compensation.m` (`cfg.full_compensation_realization`, set in
`configs/realization_receiver_config.m`), which is the Codex higher-order study (`ho_engine.m`) moved into `Code/`
(bit-exact against its cached results). Fig. 19 (`smoke_realization_block_snr.m`, `long_realization_block_snr.m`) uses the
same realization.
Since 2026-12-07 this realization also covers the timing recovery (P = 1): `eepn.rx.compensate` routes 'TR' to
`full_compensation.m` when the 'components' realization is set. The scripts of Fig. 10 and 11 and the quick check
`smoke_tr_feedforward_tracking.m` use it with the ideal low-pass `cfg.full_compensation_cutoff_hz` (also genie-aided).

## Seeds and random generator (Fig. 8-11, 14-19; 2026-12-23)

The production profiles of these scripts use the settings and seeds of the exported paper data. The generator is set
explicitly, since the MATLAB client uses `twister` and the parfor workers use `threefry` by default, and `rng(seed)`
keeps the type: `threefry` in `eepn.sim.realization_block_error_power` (Fig. 18 and 19, exported from parfor workers),
`twister` in all others.

| Fig. | Production run | Seeds |
|---|---|---|
| 8 | 30 realizations x 2^18 symbols (P >= 1), 240 for CPR | 801..806, 901..924; CPR also 1001..1090, 2001..2120 |
| 9 | 200 realizations x 2^18 symbols | 201..400 |
| 10 | 24 realizations x 3e6 symbols, with transmitter phase noise (`cfg.linewidth_Tx = cfg.linewidth`) | 101..124 |
| 11 | 1 realization x 3e6 symbols, 17 cut-off frequencies | 101 |
| 14 | 200 realizations x 1e6 symbols, shaped and uniform | 13..212 |
| 15 | 64 runs x 2e6 symbols; Monte Carlo of J: 800 windows | 1001..1064; J: 11 |
| 16 | 8 runs x 2e6 symbols; J as in Fig. 15 | 12..19 |
| 17 | genie-aided 300 x 1e7 symbols; data-aided and blind 300 x 1e6 | 2012..2311; 12..311 |
| 18 | EEPN only and both: 6000 realizations of 20 blocks (B = 50000) each, run from `eepn_jlt_scratch_fig18_full_system`; AWGN only: 120 000 blocks of 2026-12-09, drawn in 8 parallel parts (the script draws them with seed 1) | EEPN only: 10001..16000; both: 1001..7000 (the first 332 are those of Fig. 19) |
| 19 | 332 realizations of 20 blocks (B = 50000), three iterations; TR and P = 8 also with one iteration | 1001..1332 |

## Main text

Numbers from `eepn_jlt_shared/paper.aux` (build of 2026-12-22); all figures are included via `\tikzfig{<name>}` from `tikz/<name>.tex`.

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
| 10 | `fig:realization:jitter_psd` | `realization_jitter_psd` | `data/realization/tr_ff_smoke/` (`psd_avgTx_*.csv`, `psd_theory_dense.csv`) | `export_timing_offset_psd_for_paper.m` |
| 11 | `fig:realization:tracking` | `realization_tracking` | `data/realization/tracking_theory_snr.csv`, `tr_snr_awgn_blind.csv` | `export_timing_recovery_snr_for_paper.m` (theory and markers) |
| 12 | `fig:instantaneous:eigenvalues` | `eigenvalues` | `data/eigenvalues/` | `export_eigenvalues_for_paper.m` |
| 13 | `fig:instantaneous:ccdf` | `ccdf_distortion_power` | `data/ccdf_distortion_power/` | `compare_compensation_schemes_deep_tail.m` (production profile; see the status table above) |
| 14 | `fig:instantaneous:error_power` | `ccdf_error_power` | `data/ccdf_error_power/` | `export_error_power_ccdf_for_paper.m` (`compare_error_power_compound.m` plots directly) |
| 15 | `fig:instantaneous:acf` | `error_power_acf` | `data/error_power_acf_4cases/` (`*_acf_lonorm.csv`) | `export_error_power_acf_for_paper.m` |
| 16 | `fig:statistics:psd` | `error_power_psd` | `data/error_power_acf_4cases/` (`*_psd_lonorm_*.csv`) | `export_error_power_acf_for_paper.m` |
| 17 | `fig:block:ccdf` | `block_ccdf` | `data/blocklength_sim/block_ccdf_*_CPR.csv`; theory: `data/blocklength/satt_awgn_CPR_B*_s0.csv`, `data/ccdf_error_power/CPR_theory.csv` | simulation: `export_block_error_power_ccdf_for_paper.m`; theory: `export_satterthwaite_awgn_for_paper.m`, `export_error_power_ccdf_for_paper.m` |
| 18 | `fig:block:awgn` | `block_awgn_pdf` | `data/awgn_pdf/` | EEPN only and both, full system: `export_block_error_power_pdf_for_paper.m`; theory and AWGN only: `plot_awgn_combination_pdf.m` (N' = 52); production profiles: 120 000 blocks |
| 19 | `fig:realization:block_snr` | `realization_block_snr` | `data/realization/block_snr_*.csv`, `block_snr_sim/`, `block_snr_sim_1iteration/` | theory: `export_realization_theory_for_paper.m` (N' = 52); markers: `long_realization_block_snr.m` (once with `blind_iterations = 3`, once with 1) |
| 20 | `fig:block:satt` | `block_satterthwaite` | `data/blocklength/` | `export_satterthwaite_awgn_for_paper.m` (N' = 52) |
| 21 | `fig:block:snr_loss` | `block_snr_loss` | `data/snr_loss/` | `export_snr_loss_for_paper.m` (N' = 52) |

## Commented out in the paper

| Label | File in paper | Data | Script |
|---|---|---|---|
| `fig:TGN:weight_power` | `tikz/weight_power.tex` | `data/weight_power/` | `export_weight_power_for_paper.m` |
| `fig:block:satt_awgn` | `tikz/block_satterthwaite_awgn.tex` | `data/blocklength/` | as #20 |

## Not included in the paper

`figures/` in `eepn_jlt_shared` also holds PNGs that no `\includegraphics` uses: `AKF_Instantaneous.png`,
`CCDF_Instantaneous.png`, `Equivalente_Blocklänge.png`, `Mean_Variance_EEPN_Distortion_Power.png`,
`EEPN_AWGN_Kombi_Faltung.png`, `compensation/SNR_Timing_Recovery_Bandwidth.png`. Their scripts are not copied here.
