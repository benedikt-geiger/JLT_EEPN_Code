%COMPARE_CPR_MODES Compare the CPR model against its three simulated
%modes ('phase_based', 'data_aided', 'blind'; see CPR.m), both as a
%function of symbol index and as a CCDF.
%
%   Reference parameters match compare_compensation_schemes.m (ECOC26
%   system model, Tex_Code/tex_files/02_system_model.tex).

clear; close all;
addpath('..');

rng(2);

%% Parameters
cfg.symbol_rate = 130e9;                    % Symbol rate in Baud
cfg.linewidth = 115e3;                      % LO linewidth in Hz
cfg.fiber_length = 2850;                    % Fiber length in km

cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.snr = 1300;                             % SNR in dB (effectively noise-free; isolates EEPN)

cfg.num_transmission_symbols = 2e5;         % Number of modulation symbols

cfg.D_cd = 23e-12/(1e-9);                   % Chromatic dispersion parameter in s/(km*m)

cfg.CPR_window_length = 500;                % Averaging/block window for data_aided/blind CPR
cfg.CPR_BPS_num_test_phases = 32;           % Trial angles for CPR_mode = 'blind'
cfg.block_length_SNR_evaluation = 500;     % Moving-variance window for error-power estimation

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);

%% Transmitter, channel and receiver front end
[Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);



%% Model: instantaneous EEPN distortion power (+ background noise)
EEPN_power_model_CPR = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
sigma_model_CPR = cfg.system_noise_power + EEPN_power_model_CPR;

%% Simulation: the three CPR modes
CPR_modes = {'phase_based', 'data_aided', 'blind'};
sigma_sim = cell(size(CPR_modes));
mean_sim = zeros(size(CPR_modes));
var_sim = zeros(size(CPR_modes));

for m = 1:numel(CPR_modes)
    cfg_m = cfg;
    cfg_m.CPR_mode = CPR_modes{m};
    Rx_symbols_CPR_m = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg_m);
    sigma_sim{m} = estimate_moving_error_power(Rx_symbols_CPR_m, Tx_symbols, cfg_m);
    mean_sim(m) = mean(sigma_sim{m});
    var_sim(m) = var(sigma_sim{m});
end

discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);
mean_model = mean(discard(sigma_model_CPR));
var_model = var(discard(sigma_model_CPR));

% Theoretical mean/variance (closed-form, generalized chi-square moments;
% see calculate_theoretical_moments.m). Shares the eigenvalues used for
% the theoretical CCDF in Plot 2 below.
lambda_CPR = calculate_theoretical_eigenvalues_CPR(cfg);
[mean_theory, var_theory] = calculate_theoretical_moments(lambda_CPR, cfg);

fprintf('Mean total power: Model=%.3e, Theory=%.3e', mean_model, mean_theory);
for m = 1:numel(CPR_modes)
    fprintf(', Sim(%s)=%.3e', CPR_modes{m}, mean_sim(m));
end
fprintf('\n');
fprintf('Variance of total power: Model=%.3e, Theory=%.3e', var_model, var_theory);
for m = 1:numel(CPR_modes)
    fprintf(', Sim(%s)=%.3e', CPR_modes{m}, var_sim(m));
end
fprintf('\n');

%% Plot 1: distortion/error power over symbol index
N = cfg.num_transmission_symbols;
idx_model = (cfg.discard_symbols_analysis+1):(N-cfg.discard_symbols_analysis);
idx_sim = (cfg.discard_symbols_analysis+1):(N-cfg.discard_symbols_analysis-1);
down = 50;   % downsample factor for plotting speed only
sigma_model_CPR_trim = discard(sigma_model_CPR);

figure(); hold on;
plot(idx_model(1:down:end), sigma_model_CPR_trim(1:down:end), 'k', 'LineWidth', 1.5);
for m = 1:numel(CPR_modes)
    plot(idx_sim(1:down:end), sigma_sim{m}(1:down:end), 'LineWidth', 1);
end
xlabel('Symbol index'); ylabel('Total power (EEPN + noise)');
legend([{'Model'}, CPR_modes], 'Interpreter', 'none');
title('CPR: power over time, model vs. simulated modes');
grid on;

%% Plot 2: CCDF
figure(); hold on;
[f_mod, t_mod] = ecdf(discard(sigma_model_CPR));
semilogy(t_mod, 1-f_mod, 'k--', 'LineWidth', 2);
for m = 1:numel(CPR_modes)
    [f_sim, t_sim] = ecdf(sigma_sim{m});
    semilogy(t_sim, 1-f_sim, 'LineWidth', 2);
end

% Theoretical CCDF (instantaneous EEPN distortion power, saddlepoint
% approximation): see calculate_theoretical_ccdf.m. lambda_CPR was
% already computed above for the mean/variance comparison.
power_values_CPR = linspace(max(min(t_mod), eps), max(t_mod), 1000);
ccdf_theory_CPR = calculate_theoretical_ccdf(power_values_CPR, lambda_CPR, cfg);
semilogy(power_values_CPR, ccdf_theory_CPR, 'k:', 'LineWidth', 2);

set(gca, 'YScale', 'log');
ylim([1e-3 1]);
xlabel('Total power (EEPN + noise)'); ylabel('CCDF');
legend([{'Model'}, CPR_modes, {'Theory'}], 'Interpreter', 'none');
title('CPR: CCDF, model vs. simulated modes');
grid on;
