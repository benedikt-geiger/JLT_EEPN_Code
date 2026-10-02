%COMPARE_COMPENSATION_SCHEMES Compare model vs. simulated EEPN distortion
%power for the four receiver compensation stages (LO-PC, CPR, timing
%recovery, full/adaptive compensation).
%
%   The physical system parameters (symbol rate, linewidth, accumulated
%   dispersion, SNR) come from configs/system_config.m; set system_name
%   below to switch between 'ZR', 'ZRplus', 'Submarine' and 'Terrestrial'
%   ('legacy_2850km' reproduces the results from before the presets existed).
%   num_transmission_symbols is kept moderate here for a fast sanity check;
%   increase it for CCDF tails deep enough to be paper-quality.
%
%   This script replaces Many_Iterations_Clean_TGN_Comparion_Mitigation.m
%   as the validation harness for the eight compensation functions in
%   this folder (LO_phase_cancellation, CPR, timing_recovery,
%   full_compensation and their calculate_EEPN_distortion_power_*
%   counterparts).

clear; close all;
addpath('..'); addpath('../configs');

rng(1);

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters
cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = 2e5;         % Number of modulation symbols

cfg.CPR_window_length = 500;                % Averaging/block window for CPR, in symbols (all modes)
cfg.CPR_mode = 'data_aided';                % 'phase_based' | 'data_aided' | 'blind', see CPR.m
cfg.CPR_BPS_num_test_phases = 32;           % Trial angles for CPR_mode = 'blind' (blind_phase_search.m)
cfg.block_length_SNR_evaluation = 1000;     % Moving-variance window for error-power estimation

cfg.compensation_order = 10;                % Polynomial order m for full_compensation
cfg.compensation_filter_taps = 60;          % One-sided FIR taps for timing_recovery/full_compensation.
% See experiments/compare_timing_recovery_modes.m for the taps sweep
% that motivates 60 over the previous default of 15 (closes the
% phase_based-vs-model gap from ~3% to <1%; not a 1sps-vs-2sps effect).
cfg.compensation_block_length = 1000;       % Block length for the overlap-add FDPE filter
cfg.compensation_block_overlap = 0.95;      % Block overlap ratio for the overlap-add FDPE filter

cfg.timing_recovery_mode = 'phase_based';   % 'phase_based' | 'data_aided' | 'blind', see timing_recovery.m
cfg.timing_recovery_data_aided_algorithm = 'xcorr_fft';  % only option, see timing_recovery.m
cfg.timing_recovery_akf_length = 30;                     % One-sided lags for the 'xcorr_fft' algorithm.
% See experiments/compare_timing_recovery_modes.m for the AKF-length
% sweep that motivates 30 over the previous default of 3 (closes the
% xcorr_fft-vs-model gap from ~7.4% to ~4%; the a0/a1 decomposition there
% also shows the whole phase_based/data_aided gap is a1 estimation noise,
% not a0).
cfg.timing_recovery_xcorr_block_length = 450;            % Block length for 'xcorr_fft's own cross-correlation (a1 only).
% Deliberately separate from cfg.compensation_block_length above (the FIR
% update rate, shared by every mode) -- see private/estimate_data_aided_
% timing_slope.m and experiments/compare_timing_recovery_modes.m for the
% sweep that motivates 450 over the previous shared default of 1000
% (~1.6% vs. ~4.7% above model).

cfg.full_compensation_mode = 'phase_based';       % 'phase_based' | 'data_aided' | 'blind', see full_compensation.m
cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';  % xcorr_fft wins at every
% order once its filter is built directly on its own fitted lag grid
% (see full_compensation.m and private/apply_data_aided_full_
% compensation_filter.m) instead of being rescaled onto cfg.compensation_
% filter_taps like every other estimator -- that rescaling used to make
% 'xcorr_fft' get WORSE with order; see experiments/compare_full_
% compensation_modes.m for the fixed sweep.
cfg.full_compensation_akf_length = 50;            % One-sided lags for full_compensation_data_aided_algorithm = 'xcorr_fft'.
% Robust across order (1.09x-1.56x of the model from order 1 to 10, see
% experiments/compare_full_compensation_modes.m); larger AKF continues
% to help up to ~50, then degrades again (the usual bias-variance
% tradeoff), unlike before this fix where more lags never helped.
cfg.full_compensation_blind_gn_iterations = 8;    % Gauss-Newton steps per block for full_compensation_mode = 'blind'
cfg.full_compensation_blind_lm_damping = 1e-5;    % Levenberg-Marquardt relative damping for the same.
% See experiments/compare_full_compensation_modes.m for the damping/
% iteration sweep: damping much above 1e-5 stalls convergence (the
% correction stays close to 0), and more than 8 iterations did not help
% further at these reference parameters.

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);   % >= one filter block (the overlap-add filter leaves the first/last block half empty; matters for N_CD < 500, e.g. 'ZR')

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);

%% Transmitter, channel and receiver front end
[Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up] = generate_received_symbols(cfg);

%% Simulation: apply the four compensation schemes
Rx_symbols_LO_PC = LO_phase_cancellation(Rx_symbols, Rx_phi, cfg);
Rx_symbols_CPR = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg);
[Rx_symbols_TR, EEPN_power_model_TR] = timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg);
[Rx_symbols_full, EEPN_power_model_full] = full_compensation(Rx_symbols, Tx_symbols, Rx_phi, cfg);

%% Model: instantaneous EEPN distortion power (excludes background noise)
EEPN_power_model_LO_PC = calculate_EEPN_distortion_power_LO_phase_cancellation(Rx_phi, cfg);
EEPN_power_model_CPR = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
% EEPN_power_model_TR and EEPN_power_model_full were already returned above.

%% Theoretical eigenvalues and closed-form mean/variance
% See calculate_theoretical_moments.m. Timing recovery and full
% compensation are the order=1 and order=cfg.compensation_order cases of
% the same eigenvalue family. Shares the eigenvalues used for the
% theoretical CCDF below.
lambda_LO_PC = calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg);
lambda_CPR_theory = calculate_theoretical_eigenvalues_CPR(cfg);
lambda_TR_theory = calculate_theoretical_eigenvalues_compensation(cfg, 1);
lambda_full_theory = calculate_theoretical_eigenvalues_compensation(cfg, cfg.compensation_order);

[mean_theory_LO_PC, var_theory_LO_PC] = calculate_theoretical_moments(lambda_LO_PC, cfg);
[mean_theory_CPR, var_theory_CPR] = calculate_theoretical_moments(lambda_CPR_theory, cfg);
[mean_theory_TR, var_theory_TR] = calculate_theoretical_moments(lambda_TR_theory, cfg);
[mean_theory_full, var_theory_full] = calculate_theoretical_moments(lambda_full_theory, cfg);

%% Evaluate simulated error power
sigma_simulation_LO_PC = estimate_moving_error_power(Rx_symbols_LO_PC, Tx_symbols, cfg);
sigma_simulation_CPR = estimate_moving_error_power(Rx_symbols_CPR, Tx_symbols, cfg);
sigma_simulation_TR = estimate_moving_error_power(Rx_symbols_TR, Tx_symbols, cfg);
sigma_simulation_full = estimate_moving_error_power(Rx_symbols_full, Tx_symbols, cfg);

%% Model: total power (EEPN + background noise), edges discarded
discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);

sigma_model_LO_PC = cfg.system_noise_power + discard(EEPN_power_model_LO_PC);
sigma_model_CPR = cfg.system_noise_power + discard(EEPN_power_model_CPR);
sigma_model_TR = cfg.system_noise_power + discard(EEPN_power_model_TR);
sigma_model_full = cfg.system_noise_power + discard(EEPN_power_model_full);

%% Sanity check: nested least-squares subspaces can only reduce the residual
mean_LO_PC = mean(discard(EEPN_power_model_LO_PC));
mean_CPR = mean(discard(EEPN_power_model_CPR));
mean_TR = mean(discard(EEPN_power_model_TR));
mean_full = mean(discard(EEPN_power_model_full));

fprintf('Mean instantaneous model EEPN power: LO-PC=%.3e, CPR=%.3e, TR=%.3e, Full=%.3e\n', ...
    mean_LO_PC, mean_CPR, mean_TR, mean_full);
assert(mean_LO_PC >= mean_CPR, 'Expected mean(LO-PC) >= mean(CPR).');
assert(mean_CPR >= mean_TR, 'Expected mean(CPR) >= mean(timing recovery).');
assert(mean_TR >= mean_full, 'Expected mean(timing recovery) >= mean(full compensation).');
disp('Sanity check passed: LO-PC >= CPR >= timing recovery >= full compensation.');

%% Mean and variance: model vs. theory (closed-form) vs. simulation
var_LO_PC = var(discard(EEPN_power_model_LO_PC));
var_CPR = var(discard(EEPN_power_model_CPR));
var_TR = var(discard(EEPN_power_model_TR));
var_full = var(discard(EEPN_power_model_full));

fprintf('Mean EEPN power:     Model  LO-PC=%.3e, CPR=%.3e, TR=%.3e, Full=%.3e\n', ...
    mean_LO_PC, mean_CPR, mean_TR, mean_full);
fprintf('Mean EEPN power:     Theory LO-PC=%.3e, CPR=%.3e, TR=%.3e, Full=%.3e\n', ...
    mean_theory_LO_PC, mean_theory_CPR, mean_theory_TR, mean_theory_full);
fprintf('Mean EEPN power:     Sim    LO-PC=%.3e, CPR=%.3e, TR=%.3e, Full=%.3e\n', ...
    mean(sigma_simulation_LO_PC), mean(sigma_simulation_CPR), mean(sigma_simulation_TR), mean(sigma_simulation_full));
fprintf('Variance EEPN power: Model  LO-PC=%.3e, CPR=%.3e, TR=%.3e, Full=%.3e\n', ...
    var_LO_PC, var_CPR, var_TR, var_full);
fprintf('Variance EEPN power: Theory LO-PC=%.3e, CPR=%.3e, TR=%.3e, Full=%.3e\n', ...
    var_theory_LO_PC, var_theory_CPR, var_theory_TR, var_theory_full);
fprintf('Variance EEPN power: Sim    LO-PC=%.3e, CPR=%.3e, TR=%.3e, Full=%.3e\n', ...
    var(sigma_simulation_LO_PC), var(sigma_simulation_CPR), var(sigma_simulation_TR), var(sigma_simulation_full));

%% CCDF comparison plot
[f_sim_LO_PC, t_sim_LO_PC] = ecdf(sigma_simulation_LO_PC);
[f_sim_CPR, t_sim_CPR] = ecdf(sigma_simulation_CPR);
[f_sim_TR, t_sim_TR] = ecdf(sigma_simulation_TR);
[f_sim_full, t_sim_full] = ecdf(sigma_simulation_full);
[f_mod_LO_PC, t_mod_LO_PC] = ecdf(sigma_model_LO_PC);
[f_mod_CPR, t_mod_CPR] = ecdf(sigma_model_CPR);
[f_mod_TR, t_mod_TR] = ecdf(sigma_model_TR);
[f_mod_full, t_mod_full] = ecdf(sigma_model_full);

% Theoretical CCDF (instantaneous EEPN distortion power, saddlepoint
% approximation): see calculate_theoretical_ccdf.m. lambda_LO_PC,
% lambda_CPR_theory, lambda_TR_theory and lambda_full_theory were already
% computed above for the mean/variance comparison.
power_values_LO_PC = linspace(max(min(t_mod_LO_PC), eps), max(t_mod_LO_PC), 1000);
power_values_CPR = linspace(max(min(t_mod_CPR), eps), max(t_mod_CPR), 1000);
power_values_TR = linspace(max(min(t_mod_TR), eps), max(t_mod_TR), 1000);
power_values_full = linspace(max(min(t_mod_full), eps), max(t_mod_full), 1000);

ccdf_theory_LO_PC = calculate_theoretical_ccdf(power_values_LO_PC, lambda_LO_PC, cfg);
ccdf_theory_CPR = calculate_theoretical_ccdf(power_values_CPR, lambda_CPR_theory, cfg);
ccdf_theory_TR = calculate_theoretical_ccdf(power_values_TR, lambda_TR_theory, cfg);
ccdf_theory_full = calculate_theoretical_ccdf(power_values_full, lambda_full_theory, cfg);

% Same color per stage across Sim/Model/Theory (solid/dashed/dotted).
stage_colors = lines(4);

figure(); hold on;
semilogy(t_sim_LO_PC, 1-f_sim_LO_PC, '-', 'Color', stage_colors(1,:), 'LineWidth', 2);
semilogy(t_sim_CPR, 1-f_sim_CPR, '-', 'Color', stage_colors(2,:), 'LineWidth', 2);
semilogy(t_sim_TR, 1-f_sim_TR, '-', 'Color', stage_colors(3,:), 'LineWidth', 2);
semilogy(t_sim_full, 1-f_sim_full, '-', 'Color', stage_colors(4,:), 'LineWidth', 2);
semilogy(t_mod_LO_PC, 1-f_mod_LO_PC, '--', 'Color', stage_colors(1,:), 'LineWidth', 2);
semilogy(t_mod_CPR, 1-f_mod_CPR, '--', 'Color', stage_colors(2,:), 'LineWidth', 2);
semilogy(t_mod_TR, 1-f_mod_TR, '--', 'Color', stage_colors(3,:), 'LineWidth', 2);
semilogy(t_mod_full, 1-f_mod_full, '--', 'Color', stage_colors(4,:), 'LineWidth', 2);
semilogy(power_values_LO_PC, ccdf_theory_LO_PC, ':', 'Color', stage_colors(1,:), 'LineWidth', 2);
semilogy(power_values_CPR, ccdf_theory_CPR, ':', 'Color', stage_colors(2,:), 'LineWidth', 2);
semilogy(power_values_TR, ccdf_theory_TR, ':', 'Color', stage_colors(3,:), 'LineWidth', 2);
semilogy(power_values_full, ccdf_theory_full, ':', 'Color', stage_colors(4,:), 'LineWidth', 2);
set(gca, 'YScale', 'log');
ylim([1e-3 1]);
legend(["Sim: LO-PC", "Sim: CPR", "Sim: Timing", "Sim: Full", ...
    "Model: LO-PC", "Model: CPR", "Model: Timing", "Model: Full", ...
    "Theory: LO-PC", "Theory: CPR", "Theory: Timing", "Theory: Full"]);
xlabel('Distortion power'); ylabel('CCDF');
title('EEPN distortion power: model vs. simulation vs. theory');
grid on;
