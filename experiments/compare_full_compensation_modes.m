%COMPARE_FULL_COMPENSATION_MODES Compare the full-compensation (order-m
%adaptive filtering) model against its three simulated modes
%('phase_based', 'data_aided', 'blind'; see full_compensation.m), both as
%a function of symbol index and as a CCDF.
%
%   Note: 'blind' takes noticeably longer to run than the other modes
%   (order 10, cfg.full_compensation_blind_gn_iterations Gauss-Newton
%   iterations per block, each needing order+1 IFFT/conv pairs) -- about
%   a minute at the reference parameters below, versus seconds for
%   'phase_based'/'data_aided'.
%
%   System parameters come from configs/system_config.m, as in
%   compare_compensation_schemes.m (default 'Terrestrial', noise-free).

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

cfg.CPR_window_length = 500;                % Data-aided/blind CPR averaging window (order-0 stage)
cfg.CPR_BPS_num_test_phases = 32;           % Trial angles for the blind mode's CPR order-0 stage
cfg.block_length_SNR_evaluation = 1000;     % Moving-variance window for error-power estimation

cfg.compensation_order = 2;                % Polynomial order m
cfg.compensation_filter_taps = 60;          % One-sided FIR taps for the block FDPE filter
cfg.compensation_block_length = 1000;       % Block length for the overlap-add FDPE filter
cfg.compensation_block_overlap = 0.95;      % Block overlap ratio for the overlap-add FDPE filter

cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';
% See full_compensation.m for why an earlier version got worse with order: it rescaled a fit valid only
% within +/-full_compensation_akf_length lags out to +/-half, amplifying
% noise by (half/AKF)^p; the filter is now built directly on its own
% fitted lag grid instead, following the reference approach in
% KnowledgeDataBase/MasterThesis/EEPN_for_OFC.m).
cfg.full_compensation_akf_length = 50;      % One-sided lags for full_compensation_data_aided_algorithm = 'xcorr_fft'.
% Sweep at order=10 (see full_compensation.m and Plot 3 below): robust
% across order (1.09x-1.56x of the model, order 1 to 10); more lags help
% up to ~50, then the usual bias-variance tradeoff sets in again.
cfg.full_compensation_blind_gn_iterations = 8;   % Gauss-Newton steps per block for full_compensation_mode = 'blind'
cfg.full_compensation_blind_lm_damping = 1e-5;   % Levenberg-Marquardt relative damping.
% Sweep at order=10: damping 1e-3 (the naive first guess) stalls
% convergence almost completely; 1e-5 (chosen) and 1e-6 perform the same;
% more than 8 iterations did not help further at these parameters.

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);   % >= one filter block (the overlap-add filter leaves the first/last block half empty; matters for N_CD < 500, e.g. 'ZR')

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);

%% Transmitter, channel and receiver front end
[Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);

%% Model: instantaneous EEPN distortion power (+ background noise)
EEPN_power_model_full = calculate_EEPN_distortion_power_full_compensation(Rx_phi, cfg);
sigma_model_full = cfg.system_noise_power + EEPN_power_model_full;

%% Simulation: the three full_compensation modes
FC_modes = {'phase_based', 'data_aided', 'blind'};
sigma_sim = cell(size(FC_modes));
mean_sim = zeros(size(FC_modes));
var_sim = zeros(size(FC_modes));

for m = 1:numel(FC_modes)
    cfg_m = cfg;
    cfg_m.full_compensation_mode = FC_modes{m};
    fprintf('Running full_compensation_mode = %s...\n', FC_modes{m});
    Rx_symbols_full_m = full_compensation(Rx_symbols, Tx_symbols, Rx_phi, cfg_m);
    sigma_sim{m} = estimate_moving_error_power(Rx_symbols_full_m, Tx_symbols, cfg_m);
    mean_sim(m) = mean(sigma_sim{m});
    var_sim(m) = var(sigma_sim{m});
end

discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);
mean_model = mean(discard(sigma_model_full));
var_model = var(discard(sigma_model_full));

% Theoretical mean/variance (closed-form, generalized chi-square moments;
% see calculate_theoretical_moments.m). Full compensation is the
% order=cfg.compensation_order case of the general polynomial-
% compensation eigenvalue family. Shares the eigenvalues used for the
% theoretical CCDF in Plot 2 below.
lambda_full = calculate_theoretical_eigenvalues_compensation(cfg, cfg.compensation_order);
[mean_theory, var_theory] = calculate_theoretical_moments(lambda_full, cfg);

fprintf('Mean total power: Model=%.3e, Theory=%.3e', mean_model, mean_theory);
for m = 1:numel(FC_modes)
    fprintf(', Sim(%s)=%.3e', FC_modes{m}, mean_sim(m));
end
fprintf('\n');
fprintf('Variance of total power: Model=%.3e, Theory=%.3e', var_model, var_theory);
for m = 1:numel(FC_modes)
    fprintf(', Sim(%s)=%.3e', FC_modes{m}, var_sim(m));
end
fprintf('\n');

%% Plot 1: distortion/error power over symbol index
N = cfg.num_transmission_symbols;
idx_model = (cfg.discard_symbols_analysis+1):(N-cfg.discard_symbols_analysis);
idx_sim = (cfg.discard_symbols_analysis+1):(N-cfg.discard_symbols_analysis-1);
down = 50;   % downsample factor for plotting speed only
sigma_model_full_trim = discard(sigma_model_full);

figure(); hold on;
plot(idx_model(1:down:end), sigma_model_full_trim(1:down:end), 'k', 'LineWidth', 1.5);
for m = 1:numel(FC_modes)
    plot(idx_sim(1:down:end), sigma_sim{m}(1:down:end), 'LineWidth', 1);
end
xlabel('Symbol index'); ylabel('Total power (EEPN + noise)');
legend([{'Model'}, FC_modes], 'Interpreter', 'none');
title('Full compensation: power over time, model vs. simulated modes');
grid on;

%% Plot 2: CCDF
figure(); hold on;
[f_mod, t_mod] = ecdf(discard(sigma_model_full));
semilogy(t_mod, 1-f_mod, 'k--', 'LineWidth', 2);
for m = 1:numel(FC_modes)
    [f_sim, t_sim] = ecdf(sigma_sim{m});
    semilogy(t_sim, 1-f_sim, 'LineWidth', 2);
end

% Theoretical CCDF (instantaneous EEPN distortion power, saddlepoint
% approximation): lambda_full was already computed above for the
% mean/variance comparison.
power_values_full = linspace(max(min(t_mod), eps), max(t_mod), 1000);
ccdf_theory_full = calculate_theoretical_ccdf(power_values_full, lambda_full, cfg);
semilogy(power_values_full, ccdf_theory_full, 'k:', 'LineWidth', 2);

set(gca, 'YScale', 'log');
ylim([1e-3 1]);
xlabel('Total power (EEPN + noise)'); ylabel('CCDF');
legend([{'Model'}, FC_modes, {'Theory'}], 'Interpreter', 'none');
title('Full compensation: CCDF, model vs. simulated modes');
grid on;

%% Plot 3: how the gap to the model scales with compensation order
% Both estimators decrease their ABSOLUTE simulated error power as
% cfg.compensation_order grows (as a correctly nested/parametrized
% estimator must -- order m+1 can always reproduce order m), staying
% close to the model at roughly constant ratio -- see full_compensation.m.
% Re-running this section is slow ('blind' alone takes minutes across all
% these orders); comment it out for a quick single-order run.
orders_sweep = [1 2 3 5 7 10];
ratio_xcorr = zeros(size(orders_sweep));
ratio_blind = zeros(size(orders_sweep));

for oi = 1:numel(orders_sweep)
    cfg_o = cfg;
    cfg_o.compensation_order = orders_sweep(oi);
    cfg_o.full_compensation_akf_length = 50;   % robust across order, see above

    EEPN_o = calculate_EEPN_distortion_power_full_compensation(Rx_phi, cfg_o);
    model_mean_o = mean(discard(EEPN_o)) + cfg.system_noise_power;

    cfg_o.full_compensation_mode = 'data_aided';
    cfg_o.full_compensation_data_aided_algorithm = 'xcorr_fft';
    Rx_o = full_compensation(Rx_symbols, Tx_symbols, Rx_phi, cfg_o);
    ratio_xcorr(oi) = mean(estimate_moving_error_power(Rx_o, Tx_symbols, cfg_o))/model_mean_o;

    cfg_o.full_compensation_mode = 'blind';
    fprintf('Plot 3: order=%d, running blind (slow)...\n', orders_sweep(oi));
    Rx_o = full_compensation(Rx_symbols, Tx_symbols, Rx_phi, cfg_o);
    ratio_blind(oi) = mean(estimate_moving_error_power(Rx_o, Tx_symbols, cfg_o))/model_mean_o;
end

figure();
plot(orders_sweep, ratio_xcorr, '-o', orders_sweep, ratio_blind, '-^', 'LineWidth', 1.5);
xlabel('Compensation order m'); ylabel('Simulated error power / model');
legend('data\_aided (xcorr\_fft)', 'blind', 'Location', 'northwest');
title('Full compensation: gap to model vs. order');
grid on;
