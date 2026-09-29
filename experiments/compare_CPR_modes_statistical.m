%COMPARE_CPR_MODES_STATISTICAL Statistically safer CCDF tails for the CPR
%comparison in compare_CPR_modes.m.
%
%   Parameters and methodology (model, CPR modes, error-power estimation)
%   are copied from compare_CPR_modes.m, which is left unmodified. The
%   difference here is purely statistical: compare_CPR_modes.m builds its
%   CCDF from a single realization (rng(2), 2e5 symbols), whose samples
%   are autocorrelated, overlapping-window values (movvar/movmean) -- the
%   nominal sample count drastically overstates true independence (see
%   Code/README.md: "Überlappende Fenster nicht als unabhängige
%   Stichproben für Unsicherheitsangaben zählen").
%
%   This script instead runs M independent replications (independent rng
%   seeds, via run_independent_replications.m) of the same unmodified
%   pipeline, and plots each curve with a percentile confidence band
%   across replications (via plot_ccdf_with_ci.m), so the plot itself
%   shows where the tail estimate stops being statistically supported
%   ("Für Monte-Carlo-Unsicherheiten werden unabhängige Läufe verwendet.").
%
%   This script only reproduces the CCDF plot (Plot 2 of
%   compare_CPR_modes.m); the power-over-symbol-index plot (Plot 1) is a
%   single-realization visualization, not a tail statistic, and is left
%   to compare_CPR_modes.m.
%
%   In addition to the M-replication "Model" curve (empirical, still has
%   sampling noise/a CI band), this script also plots the closed-form
%   saddlepoint reference for that same quadratic form (see
%   calculate_theoretical_eigenvalues_CPR.m / calculate_theoretical_ccdf.m,
%   the same functions compare_CPR_modes.m itself now uses). It has no
%   Monte Carlo sampling noise at all, so it is a useful cross-check for
%   how far down the empirical "Model" band is actually tracking the true
%   distribution.

clear; close all;
addpath('..');

%% Parameters (identical to compare_CPR_modes.m, except num_transmission_symbols)
cfg.symbol_rate = 130e9;                    % Symbol rate in Baud
cfg.linewidth = 115e3;                      % LO linewidth in Hz
cfg.fiber_length = 6600;                    % Fiber length in km

cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.snr = 1300;                             % SNR in dB (effectively noise-free; isolates EEPN)

cfg.num_transmission_symbols = 5e5;         % Number of modulation symbols per replication

cfg.D_cd = 23e-12/(1e-9);                   % Chromatic dispersion parameter in s/(km*m)

cfg.CPR_window_length = 500;                % Averaging/block window for data_aided/blind CPR
cfg.CPR_BPS_num_test_phases = 32;           % Trial angles for CPR_mode = 'blind'
cfg.block_length_SNR_evaluation = 500;      % Moving-variance window for error-power estimation

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;

%% Independent replications
M = 5;                     % Number of independent Monte Carlo replications
seed_offset = 0;             % Replication r uses rng(seed_offset + r)

CPR_modes = {'phase_based', 'data_aided', 'blind'};
cfg_builder = @(cfg, mode) setfield(cfg, 'CPR_mode', mode); %#ok<SFLD>
sim_fn = @(Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up, cfg_m) ...
    estimate_moving_error_power(CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg_m), Tx_symbols, cfg_m);
model_power_fn = @calculate_EEPN_distortion_power_CPR;

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);

tic;
rep = run_independent_replications(cfg, M, CPR_modes, cfg_builder, sim_fn, model_power_fn, seed_offset);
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
% Same generalized chi-square moments as compare_CPR_modes.m (see
% calculate_theoretical_moments.m), compared here against samples pooled
% over all M independent replications instead of a single realization.
pooled_model = vertcat(rep.sigma_model{:});
mean_model = mean(pooled_model);
var_model = var(pooled_model);

lambda_CPR = calculate_theoretical_eigenvalues_CPR(cfg);
[mean_theory, var_theory] = calculate_theoretical_moments(lambda_CPR, cfg);

mean_sim = zeros(1, numel(CPR_modes));
var_sim = zeros(1, numel(CPR_modes));
for m = 1:numel(CPR_modes)
    pooled_sim_m = vertcat(rep.sigma_sim{:, m});
    mean_sim(m) = mean(pooled_sim_m);
    var_sim(m) = var(pooled_sim_m);
end

fprintf('Mean total power (pooled over M=%d replications): Model=%.3e, Theory=%.3e', M, mean_model, mean_theory);
for m = 1:numel(CPR_modes)
    fprintf(', Sim(%s)=%.3e', CPR_modes{m}, mean_sim(m));
end
fprintf('\n');
fprintf('Variance of total power (pooled over M=%d replications): Model=%.3e, Theory=%.3e', M, var_model, var_theory);
for m = 1:numel(CPR_modes)
    fprintf(', Sim(%s)=%.3e', CPR_modes{m}, var_sim(m));
end
fprintf('\n');

%% CCDF with confidence band across independent replications
figure(); hold on;
plot_ccdf_with_ci(rep.sigma_model, 'LineSpec', '--', 'Color', [0 0 0]);
for m = 1:numel(CPR_modes)
    plot_ccdf_with_ci(rep.sigma_sim(:, m).');
end

% Closed-form saddlepoint reference for the model curve (no sampling
% noise at all); spans the same power range as the empirical model curve.
% pooled_model and lambda_CPR were already computed above for the
% mean/variance comparison.
t_theory = logspace(log10(min(pooled_model)), log10(max(pooled_model)), 500);
ccdf_theory = calculate_theoretical_ccdf(t_theory, lambda_CPR, cfg);
valid_theory = ccdf_theory > 0;
semilogy(t_theory(valid_theory), ccdf_theory(valid_theory), ':', ...
    'Color', [0 0 0], 'LineWidth', 1.5);

set(gca, 'YScale', 'log');
ylim([1e-5 1]);
xlabel('Total power (EEPN + noise)'); ylabel('CCDF');
legend([{'Model'}, CPR_modes, {'Theory (saddlepoint)'}], 'Interpreter', 'none');
title(sprintf('CPR: CCDF with confidence band over M=%d independent replications', M));
grid on;
