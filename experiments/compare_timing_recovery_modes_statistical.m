%COMPARE_TIMING_RECOVERY_MODES_STATISTICAL Statistically safer CCDF tails
%for the timing-recovery comparison in compare_timing_recovery_modes.m.
%
%   Parameters and methodology (model, timing-recovery modes, error-power
%   estimation) are copied from compare_timing_recovery_modes.m, which is
%   left unmodified. The difference here is purely statistical: that
%   script builds its CCDF from a single realization (rng(2), 2e5
%   symbols), whose samples are autocorrelated, overlapping-window values
%   (movvar/movmean) -- the nominal sample count drastically overstates
%   true independence (see Code/README.md: "Überlappende Fenster nicht
%   als unabhängige Stichproben für Unsicherheitsangaben zählen").
%
%   This script instead runs M independent replications (independent rng
%   seeds, via run_independent_replications.m) of the same unmodified
%   pipeline, and plots each curve with a percentile confidence band
%   across replications (via plot_ccdf_with_ci.m), so the plot itself
%   shows where the tail estimate stops being statistically supported
%   ("Für Monte-Carlo-Unsicherheiten werden unabhängige Läufe verwendet.").
%   See compare_CPR_modes_statistical.m for the same pattern applied to
%   CPR.m instead of timing_recovery.m.
%
%   This script only reproduces the CCDF plot (Plot 2 of
%   compare_timing_recovery_modes.m); the power-over-symbol-index plot
%   (Plot 1) is a single-realization visualization, not a tail statistic,
%   and is left to compare_timing_recovery_modes.m.
%
%   In addition to the M-replication "Model" curve (empirical, still has
%   sampling noise/a CI band), this script also plots the closed-form
%   saddlepoint reference for that same quadratic form (see
%   calculate_theoretical_eigenvalues_compensation.m / order=1 /
%   calculate_theoretical_ccdf.m, the same functions
%   compare_timing_recovery_modes.m itself uses). It has no Monte Carlo
%   sampling noise at all, so it is a useful cross-check for how far down
%   the empirical "Model" band is actually tracking the true distribution.

clear; close all;
addpath('..'); addpath('../configs');

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters (identical to compare_timing_recovery_modes.m, except num_transmission_symbols)
cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = 5e5;         % Number of modulation symbols per replication

cfg.CPR_window_length = 500;                % Data-aided/blind CPR averaging window (order-0 stage)
cfg.CPR_BPS_num_test_phases = 32;           % Trial angles for blind_phase_search.m (CPR's 'blind' mode)
cfg.block_length_SNR_evaluation = 500;      % Moving-variance window for error-power estimation

cfg.compensation_filter_taps = 60;          % One-sided FIR taps for the block FDPE filter.
cfg.compensation_block_length = 1000;       % Block length for the overlap-add FDPE filter
cfg.compensation_block_overlap = 0.95;      % Block overlap ratio for the overlap-add FDPE filter

cfg.timing_recovery_akf_length = 30;                          % One-sided lags for the 'xcorr_fft' data_aided algorithm.
cfg.timing_recovery_xcorr_block_length = 450;                 % Block length for 'xcorr_fft's own cross-correlation (a1 only);
% deliberately separate from cfg.compensation_block_length below (the FIR
% update rate, shared by every mode) -- see private/estimate_data_aided_
% timing_slope.m and timing_recovery.m for the sweep that motivates 450
% over the previous shared default of 1000 (~1.6% vs. ~4.7% above model).
cfg.timing_recovery_blind_symbolsync_loop_bandwidth = 0.0009; % comm.SymbolSynchronizer NormalizedLoopBandwidth (blind/symbolsync a1).
cfg.timing_recovery_blind_symbolsync_damping_factor = 0.907;  % comm.SymbolSynchronizer DampingFactor (blind/symbolsync a1).

cfg.timing_recovery_blind_bps_num_test_phases = 128;    % Trial angles for the a0 precorrection feeding blind/xcorr ONLY
% (see compare_timing_recovery_modes.m for the sweep/rationale: blind/xcorr
% is far more sensitive to BPS's angular quantization than blind/symbolsync).
cfg.timing_recovery_blind_xcorr_akf_length = 15;        % One-sided lags for blind/xcorr (independent of timing_recovery_akf_length).
cfg.timing_recovery_blind_xcorr_block_length = 450;     % Block length for blind/xcorr's own cross-correlation.

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);   % >= one filter block (the overlap-add filter leaves the first/last block half empty; matters for N_CD < 500, e.g. 'ZR')
% Empirically calibrated (see timing_recovery.m); recalibrate if the loop
% parameters above or the TED change.
cfg.timing_recovery_blind_symbolsync_scale = 0.54*2*pi/cfg.CD_memory;

%% Independent replications
M = 5;                      % Number of independent Monte Carlo replications
seed_offset = 0;            % Replication r uses rng(seed_offset + r)

TR_modes = {'phase_based', 'xcorr_fft', 'blind_symbolsync', 'blind_xcorr'};
cfg_builder = @build_tr_cfg;
sim_fn = @(Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up, cfg_m) ...
    estimate_moving_error_power(timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg_m), Tx_symbols, cfg_m);
model_power_fn = @calculate_EEPN_distortion_power_timing_recovery;

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);

tic;
rep = run_independent_replications(cfg, M, TR_modes, cfg_builder, sim_fn, model_power_fn, seed_offset);
elapsed = toc;

n_model_per_run = numel(rep.sigma_model{1});
n_sim_per_run = numel(rep.sigma_sim{1, 1});
fprintf(['Ran M=%d independent replications (%.1f s total, %.2f s/replication).\n' ...
    'Nominal samples fed to the CCDF: model %d x %d = %d, sim %d x %d = %d\n' ...
    '(these are autocorrelated within a run; only the run-to-run spread over\n' ...
    'M=%d independent replications reflects genuine statistical uncertainty --\n' ...
    'see the confidence band in the plot).\n'], ...
    M, elapsed, elapsed/M, ...
    M, n_model_per_run, M*n_model_per_run, M, n_sim_per_run, M*n_sim_per_run, M);

%% Mean and variance: pooled empirical (Model, Sim) vs. theory (closed-form)
% Same generalized chi-square moments as compare_timing_recovery_modes.m
% (see calculate_theoretical_moments.m), compared here against samples
% pooled over all M independent replications instead of a single
% realization. Timing recovery is the order=1 case of the general
% polynomial-compensation eigenvalue family, see
% calculate_theoretical_eigenvalues_compensation.m.
pooled_model = vertcat(rep.sigma_model{:});
mean_model = mean(pooled_model);
var_model = var(pooled_model);

lambda_TR = calculate_theoretical_eigenvalues_compensation(cfg, 1);
[mean_theory, var_theory] = calculate_theoretical_moments(lambda_TR, cfg);

mean_sim = zeros(1, numel(TR_modes));
var_sim = zeros(1, numel(TR_modes));
for m = 1:numel(TR_modes)
    pooled_sim_m = vertcat(rep.sigma_sim{:, m});
    mean_sim(m) = mean(pooled_sim_m);
    var_sim(m) = var(pooled_sim_m);
end

fprintf('Mean total power (pooled over M=%d replications): Model=%.3e, Theory=%.3e', M, mean_model, mean_theory);
for m = 1:numel(TR_modes)
    fprintf(', Sim(%s)=%.3e', TR_modes{m}, mean_sim(m));
end
fprintf('\n');
fprintf('Variance of total power (pooled over M=%d replications): Model=%.3e, Theory=%.3e', M, var_model, var_theory);
for m = 1:numel(TR_modes)
    fprintf(', Sim(%s)=%.3e', TR_modes{m}, var_sim(m));
end
fprintf('\n');

%% CCDF with confidence band across independent replications
figure(); hold on;
plot_ccdf_with_ci(rep.sigma_model, 'LineSpec', '--', 'Color', [0 0 0]);
for m = 1:numel(TR_modes)
    plot_ccdf_with_ci(rep.sigma_sim(:, m).');
end

% Closed-form saddlepoint reference for the model curve (no sampling
% noise at all); spans the same power range as the empirical model curve.
% pooled_model and lambda_TR were already computed above for the
% mean/variance comparison.
t_theory = logspace(log10(min(pooled_model)), log10(max(pooled_model)), 500);
ccdf_theory = calculate_theoretical_ccdf(t_theory, lambda_TR, cfg);
valid_theory = ccdf_theory > 0;
semilogy(t_theory(valid_theory), ccdf_theory(valid_theory), ':', ...
    'Color', [0 0 0], 'LineWidth', 1.5);

set(gca, 'YScale', 'log');
ylim([1e-5 1]);
xlabel('Total power (EEPN + noise)'); ylabel('CCDF');
legend([{'Model'}, TR_modes, {'Theory (saddlepoint)'}], 'Interpreter', 'none');
title(sprintf('Timing recovery: CCDF with confidence band over M=%d independent replications', M));
grid on;

function cfg_m = build_tr_cfg(cfg, mode)
%BUILD_TR_CFG Map a TR_modes label to the cfg.timing_recovery_mode (and,
%for 'data_aided', cfg.timing_recovery_data_aided_algorithm) fields
%timing_recovery.m actually reads (see compare_timing_recovery_modes.m).
    cfg_m = cfg;
    switch mode
        case 'phase_based'
            cfg_m.timing_recovery_mode = 'phase_based';
        case 'blind_symbolsync'
            cfg_m.timing_recovery_mode = 'blind';
            cfg_m.timing_recovery_blind_algorithm = 'symbolsync';
        case 'blind_xcorr'
            cfg_m.timing_recovery_mode = 'blind';
            cfg_m.timing_recovery_blind_algorithm = 'xcorr';
        otherwise
            cfg_m.timing_recovery_mode = 'data_aided';
            cfg_m.timing_recovery_data_aided_algorithm = mode;
    end
end
