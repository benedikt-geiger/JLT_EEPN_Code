%COMPARE_TIMING_RECOVERY_MODES Compare the timing-recovery model against
%'phase_based', 'data_aided' (xcorr_fft) and 'blind' (see
%timing_recovery.m), both as a function of symbol index and as a CCDF.
%
%   System parameters come from configs/system_config.m, as in
%   compare_compensation_schemes.m (default 'Terrestrial', noise-free).
%   NOTE: this script used to run with 6600 km and snr = 13 dB (with a
%   stale "noise-free" comment, so noise was on while the theory has none).
%   The tuning numbers quoted in the comments below (taps / AKF-length
%   sweeps, model values like 2.713e-3) were measured with that old setup
%   and are not reproduced by the presets; use system_config(...,
%   'UseSNR', true) to switch the config's AWGN on.

clear; % close all;
addpath('..'); addpath('../configs');

rng(2);

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name, 'UseSNR', true);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters
cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = 2e5;         % Number of modulation symbols

cfg.CPR_window_length = 500;                % Data-aided/blind CPR averaging window (order-0 stage)
cfg.CPR_BPS_num_test_phases = 32;           % Trial angles for blind_phase_search.m (CPR's 'blind' mode; also used, unmodified, by timing_recovery_mode='blind'/'symbolsync')
cfg.block_length_SNR_evaluation = 500;     % Moving-variance window for error-power estimation

cfg.compensation_filter_taps = 60;          % One-sided FIR taps for the block FDPE filter.
% 15 taps leaves phase_based ~3% above the model (2.798e-3 vs 2.713e-3);
% the gap shrinks monotonically and saturates near the model value around
% 60-120 taps (60: 2.728e-3, 120: 2.726e-3) -- a filter-length/time-
% resolution effect (scale=half/taps keeps the covered CD-memory
% frequency range fixed; more taps just give the FIR filter more time-
% domain support to represent the ideal ramp), not a 1sps-vs-2sps
% bandwidth limitation (tested: compensating at 2sps did not help, see
% timing_recovery.m).
cfg.compensation_block_length = 1000;       % Block length for the overlap-add FDPE filter
cfg.compensation_block_overlap = 0.95;      % Block overlap ratio for the overlap-add FDPE filter

cfg.timing_recovery_akf_length = 30;                    % One-sided lags for the 'xcorr_fft' data_aided algorithm.
% Bias-variance tradeoff (see the sweep table below): too few lags means
% high estimation variance, too many means the local-linear phase-vs-
% frequency approximation breaks down again (bias). Sweep at these
% reference parameters: AKF=1:3.320e-3, 3(old default):2.915e-3,
% 10:2.826e-3, 30:2.822e-3 (minimum), 80:2.846e-3, 200:3.229e-3; model
% and phase_based are 2.713e-3/2.728e-3.
cfg.timing_recovery_xcorr_block_length = 450;           % Block length for 'xcorr_fft's own cross-correlation (a1 only).
% Deliberately separate from cfg.compensation_block_length below (the FIR
% update rate, shared by every mode) -- see private/estimate_data_aided_
% timing_slope.m. Sweep at these reference parameters (a0/a1 decomposition
% confirmed the gap is 100% a1 estimation noise, not a0, at every
% percentile up to 99.99%): 250:worse (too little data per xcorr block),
% 450 (minimum, ~1.6% above model) to 600 all close to optimal, 1000 (old
% shared default): ~4.7% above model. Confirmed to not measurably affect
% 'phase_based'/'blind' error power (they only use cfg.compensation_
% block_length, unaffected by this field).
cfg.timing_recovery_blind_symbolsync_loop_bandwidth = 0.0009; % comm.SymbolSynchronizer NormalizedLoopBandwidth (blind/symbolsync a1, see timing_recovery.m).
cfg.timing_recovery_blind_symbolsync_damping_factor = 0.907;  % comm.SymbolSynchronizer DampingFactor (blind/symbolsync a1).

cfg.timing_recovery_blind_bps_num_test_phases = 128;    % Trial angles for the a0 precorrection feeding blind/xcorr ONLY
% (overrides cfg.CPR_BPS_num_test_phases locally in timing_recovery.m,
% does not affect CPR_mode='blind' elsewhere or blind/symbolsync above).
% blind/xcorr (private/estimate_blind_timing_slope_xcorr.m) was found to
% be far more sensitive to BPS's angular quantization than blind/symbolsync
% is: at the default B=32, blind/xcorr only reached ~8.8% above model
% (worse than blind/symbolsync's own ~9.9% best-tuned result); B=128 here
% reaches ~2.4%, B=512 reaches ~1.7% (matching xcorr_fft almost exactly),
% but B=512 costs ~11x the runtime of B=32 for BPS -- 128 is a first,
% moderate compute/accuracy tradeoff, revisit if more accuracy is needed.
cfg.timing_recovery_blind_xcorr_akf_length = 15;        % One-sided lags for blind/xcorr (independent of timing_recovery_akf_length).
cfg.timing_recovery_blind_xcorr_block_length = 450;     % Block length for blind/xcorr's own cross-correlation.
% Both found by sweeping at B=512 (see private/estimate_blind_timing_
% slope_xcorr.m); akf_length=15 (vs. data_aided's 30) was better once BPS's
% own bias stopped dominating -- revisit together if cfg.timing_recovery_
% blind_bps_num_test_phases changes.

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);   % >= one filter block (the overlap-add filter leaves the first/last block half empty; matters for N_CD < 500, e.g. 'ZR')
% Empirically calibrated (see timing_recovery.m and private/estimate_blind_timing_slope_symbolsync.m):
% ratio to the naive guess 2*pi/CD_memory was 0.539-0.541 across two very
% different CD_memory values, so this scaling is used rather than a fixed
% constant. Recalibrate if the loop parameters above or the TED change.
cfg.timing_recovery_blind_symbolsync_scale = 0.54*2*pi/cfg.CD_memory;

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);

%% Transmitter, channel and receiver front end
[Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up] = generate_received_symbols(cfg);

%% Model: instantaneous EEPN distortion power (+ background noise)
EEPN_power_model_TR = calculate_EEPN_distortion_power_timing_recovery(Rx_phi, cfg);
sigma_model_TR = cfg.system_noise_power + EEPN_power_model_TR;

%% Simulation: the timing_recovery modes worth comparing
% The top-level cfg.timing_recovery_mode options are compared here as
% separate lines, see timing_recovery.m. 'blind' has two sub-algorithms
% (cfg.timing_recovery_blind_algorithm); both are tried and shown here.
TR_modes = {'phase_based', 'xcorr_fft', 'blind_symbolsync', 'blind_xcorr'};
sigma_sim = cell(size(TR_modes));
mean_sim = zeros(size(TR_modes));
var_sim = zeros(size(TR_modes));

for m = 1:numel(TR_modes)
    cfg_m = cfg;
    switch TR_modes{m}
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
            cfg_m.timing_recovery_data_aided_algorithm = TR_modes{m};
    end
    Rx_symbols_TR_m = timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg_m);
    sigma_sim{m} = estimate_moving_error_power(Rx_symbols_TR_m, Tx_symbols, cfg_m);
    mean_sim(m) = mean(sigma_sim{m});
    var_sim(m) = var(sigma_sim{m});
end

discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);
mean_model = mean(discard(sigma_model_TR));
var_model = var(discard(sigma_model_TR));

% Theoretical mean/variance (closed-form, generalized chi-square moments;
% see calculate_theoretical_moments.m). Timing recovery is the order=1
% case of the general polynomial-compensation eigenvalue family. Shares
% the eigenvalues used for the theoretical CCDF in Plot 2 below.
lambda_TR = calculate_theoretical_eigenvalues_compensation(cfg, 1);
[mean_theory, var_theory] = calculate_theoretical_moments(lambda_TR, cfg);

fprintf('Mean total power: Model=%.3e, Theory=%.3e', mean_model, mean_theory);
for m = 1:numel(TR_modes)
    fprintf(', Sim(%s)=%.3e', TR_modes{m}, mean_sim(m));
end
fprintf('\n');
fprintf('Variance of total power: Model=%.3e, Theory=%.3e', var_model, var_theory);
for m = 1:numel(TR_modes)
    fprintf(', Sim(%s)=%.3e', TR_modes{m}, var_sim(m));
end
fprintf('\n');

%% Plot 1: distortion/error power over symbol index
N = cfg.num_transmission_symbols;
idx_model = (cfg.discard_symbols_analysis+1):(N-cfg.discard_symbols_analysis);
idx_sim = (cfg.discard_symbols_analysis+1):(N-cfg.discard_symbols_analysis-1);
down = 50;   % downsample factor for plotting speed only
sigma_model_TR_trim = discard(sigma_model_TR);

figure(); hold on;
plot(idx_model(1:down:end), sigma_model_TR_trim(1:down:end), 'k', 'LineWidth', 1.5);
for m = 1:numel(TR_modes)
    plot(idx_sim(1:down:end), sigma_sim{m}(1:down:end), 'LineWidth', 1);
end
xlabel('Symbol index'); ylabel('Total power (EEPN + noise)');
legend([{'Model'}, TR_modes], 'Interpreter', 'none');
title('Timing recovery: power over time, model vs. simulated modes');
grid on;

%% Plot 2: CCDF
figure(); hold on;
[f_mod, t_mod] = ecdf(discard(sigma_model_TR));
semilogy(t_mod, 1-f_mod, 'k--', 'LineWidth', 2);
for m = 1:numel(TR_modes)
    [f_sim, t_sim] = ecdf(sigma_sim{m});
    semilogy(t_sim, 1-f_sim, 'LineWidth', 2);
end

% Theoretical CCDF (instantaneous EEPN distortion power, saddlepoint
% approximation): lambda_TR was already computed above for the
% mean/variance comparison.
power_values_TR = linspace(max(min(t_mod), eps), max(t_mod), 1000);
ccdf_theory_TR = calculate_theoretical_ccdf(power_values_TR, lambda_TR, cfg);
semilogy(power_values_TR, ccdf_theory_TR, 'k:', 'LineWidth', 2);

set(gca, 'YScale', 'log');
ylim([1e-3 1]);
xlabel('Total power (EEPN + noise)'); ylabel('CCDF');
legend([{'Model'}, TR_modes, {'Theory'}], 'Interpreter', 'none');
title('Timing recovery: CCDF, model vs. simulated modes');
grid on;
