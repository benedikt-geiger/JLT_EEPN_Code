%COMPARE_TIMING_JITTER_PSD Compare the simulated timing-jitter PSD (ideal
%genie-aided, data-aided xcorr_fft, and blind timing recovery) against
%the theoretical PSD from Balducci et al., "Modeling the Impact of
%Equalization-Enhanced Phase Noise on DSP in Optical Coherent Receivers",
%JLT 2025 (KnowledgeDataBase/Paper/Balduci_jlt.pdf, Eq. (13)).
%
%   System parameters come from configs/system_config.m, identical to
%   compare_compensation_schemes.m (default 'Terrestrial', noise-free).
%
%   The paper derives Eq. (13) for a windowed linear-slope fit applied
%   directly to the LO phase noise Rx_phi at the OVERSAMPLED rate fsam.
%   Our actual codebase (private/windowed_linear_fit.m, the engine behind
%   calculate_EEPN_distortion_power_timing_recovery.m and
%   timing_recovery.m) instead downsamples Rx_phi to the SYMBOL rate
%   fsym first and fits afterwards, with half-window
%   half = ceil(cfg.CD_memory/2) counted in symbols, not oversampled
%   samples. A symbol-rate-sampled Wiener process is still exactly a
%   Wiener process, with step variance sigma2_LO_symbol = 2*pi*linewidth/
%   fsym (independent of the oversampling factor), so Eq. (13) carries
%   over unchanged in form under the exact substitution
%   fsam -> fsym, sigma_pn^2 -> sigma2_LO_symbol, N_CD -> half. This
%   substitution (not a literal transcription of the paper) is what
%   theoretical_timing_jitter_psd below implements; see the plan
%   documentation for the derivation.

clear; close all;
addpath('..'); addpath('../configs');

rng(1);

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters (same as compare_compensation_schemes.m)
cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = 2e6;         % Number of modulation symbols (raised vs. the 2e5
% default in compare_compensation_schemes.m for adequate PSD frequency
% resolution/averaging; start smaller for a fast sanity run if needed).

cfg.timing_recovery_mode = 'phase_based';           % overwritten per case below
cfg.timing_recovery_data_aided_algorithm = 'xcorr_fft';
cfg.timing_recovery_akf_length = 30;
cfg.timing_recovery_xcorr_block_length = 450;   % See timing_recovery.m and private/estimate_data_aided_timing_slope.m
cfg.timing_recovery_blind_symbolsync_loop_bandwidth = 0.0009;
cfg.timing_recovery_blind_symbolsync_damping_factor = 0.907;
cfg.CPR_window_length = 500;                % Needed by CPR.m inside timing_recovery.m's data_aided/blind modes
cfg.CPR_mode = 'data_aided';
cfg.CPR_BPS_num_test_phases = 32;           % Trial angles for blind_phase_search.m (timing_recovery_mode = 'blind')
cfg.compensation_filter_taps = 60;          % Needed by apply_block_fdpe_filter (timing_recovery.m)
cfg.compensation_block_length = 1000;
cfg.compensation_block_overlap = 0.95;

cfg = init_parameter(cfg);

% beta_2 (GVD parameter), not computed by init_parameter.m; see
% KnowledgeDataBase/EEPN_distortion_distribution_power/PSD_timing_offset.m
cfg.beta_2 = cfg.lambda^2/(2*pi*cfg.c_0)*cfg.D_cd;

half = ceil(cfg.CD_memory/2);
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);   % >= one filter block (the overlap-add filter leaves the first/last block half empty; matters for N_CD < 500, e.g. 'ZR')
% Empirically calibrated (see timing_recovery.m and private/estimate_blind_timing_slope_symbolsync.m):
% ratio to the naive guess 2*pi/CD_memory was 0.539-0.541 across two very
% different CD_memory values, so this scaling is used rather than a fixed
% constant. Recalibrate if the loop parameters above or the TED change.
cfg.timing_recovery_blind_symbolsync_scale = 0.54*2*pi/cfg.CD_memory;

% Step variance of the LO phase Wiener process AT THE SYMBOL RATE, i.e.
% after downsampling by cfg.oversampling_factor -- NOT cfg.sigma2_LO,
% which is the oversampled-rate step variance used to generate Rx_phi.
sigma2_LO_symbol = 2*pi*cfg.linewidth/cfg.symbol_rate;

fprintf('CD_memory = %d symbols, half-window = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, half, cfg.discard_symbols_analysis);

% Consistency check (not a blocker): the paper's own N_CD (half-window in
% OVERSAMPLED samples) divided by the oversampling factor should
% approximately match our symbol-rate half-window.
N_CD_paper = floor(cfg.beta_2*cfg.fiber_length*cfg.symbol_rate*cfg.oversampling_factor*cfg.symbol_rate);
fprintf('Paper N_CD (oversampled) / oversampling_factor = %.1f vs. our half = %d symbols\n', ...
    N_CD_paper/cfg.oversampling_factor, half);

%% Transmitter, channel and receiver front end
[Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up] = generate_received_symbols(cfg);

discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);

%% Simulated timing-jitter slope a1 (rad/symbol) for three cases
[~, phase_fit_ideal] = calculate_EEPN_distortion_power_timing_recovery(Rx_phi, cfg);
a1_ideal = discard(phase_fit_ideal.slope);

cfg_da = cfg;
cfg_da.timing_recovery_mode = 'data_aided';
cfg_da.timing_recovery_data_aided_algorithm = 'xcorr_fft';
[~, ~, phase_fit_da] = timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg_da);
a1_da = discard(phase_fit_da.slope);

cfg_bl = cfg;
cfg_bl.timing_recovery_mode = 'blind';
[~, ~, phase_fit_bl] = timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg_bl);
a1_bl = discard(phase_fit_bl.slope);

%% Simulated PSD via Welch's method (raw units, rad^2/symbol^2/Hz), at fs = symbol_rate
% Two separate resolution requirements, both driven by half:
% 1) The overall main lobe (width ~ symbol_rate/half) needs a segment
%    length that is a healthy multiple of half just to appear at all,
%    rather than being smeared into a near-flat curve.
% 2) The PSD also has fine structure -- nulls spaced ~symbol_rate/(2*half)
%    apart, all the way out to the edge of the Nyquist range (see the
%    theory curve) -- which requires the WELCH WINDOW'S OWN main lobe to
%    be substantially narrower than that spacing, or the window smears
%    adjacent nulls together (observed for the former 2850 km reference,
%    half = 4436, i.e. the numbers below scale with R/half: an 8*half
%    segment with a Kaiser
%    beta=12 window, whose main lobe is ~9.6 bins wide, has a ~35 MHz
%    main lobe against a ~15 MHz true null spacing -- badly under-
%    resolved). A window_length of ~60*half keeps the Kaiser(12) main
%    lobe to about 1/3 of the true null spacing (verified against
%    a1_ideal: matches theory to a few % at both the first null and at
%    500 MHz), while still leaving enough segments (~13, at 50% overlap)
%    for reasonable averaging.
window_length = min(60*half, floor(length(a1_ideal)/4));
noverlap = floor(window_length/2);
nfft = 4*window_length;

% This PSD's true dynamic range spans >40 dB-decades (huge main lobe vs.
% near-zero deep nulls far out), so the window's OWN spectral leakage,
% integrated over the wide main lobe, sets a floor that swamps the true
% far-field values under a Hamming window (observed ~7 dB too high at
% 500 MHz offset, verified against a synthetic dedicated check). A Kaiser
% window with beta=12 pushes that leakage floor down by roughly an order
% of magnitude while barely narrowing the main-lobe peak estimate
% (~4.5% low vs. Hamming's ~4% low) -- use it throughout.
psd_window = kaiser(window_length, 12);

[psd_sim_ideal, f_psd] = pwelch(a1_ideal - mean(a1_ideal), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');
[psd_sim_da, ~] = pwelch(a1_da - mean(a1_da), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');
[psd_sim_bl, ~] = pwelch(a1_bl - mean(a1_bl), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');

%% Theoretical PSD (raw units), symbol-rate-adapted Eq. (13)
psd_theory = theoretical_timing_jitter_psd(f_psd, half, sigma2_LO_symbol, cfg.symbol_rate);

% Adapted Eq. (14): 3dB bandwidth of the timing-jitter PSD main lobe,
% used only to pick a sensible x-axis zoom range for plotting (the main
% lobe occupies a tiny fraction of the full Nyquist range for half in the
% thousands).
f_3dB = 0.6*cfg.symbol_rate/(2*pi*half);
f_zoom = 180*f_3dB;   % wide enough to show several sidelobes and the leakage floor's behavior

%% Plot 1: raw slope units (rad^2/symbol^2/Hz)
figure(); hold on;
plot(f_psd, psd_sim_ideal, 'LineWidth', 1.5);
plot(f_psd, psd_sim_da, 'LineWidth', 1.5);
plot(f_psd, psd_sim_bl, 'LineWidth', 1.5);
plot(f_psd, psd_theory, 'k--', 'LineWidth', 2);
set(gca, 'YScale', 'log');
xlim([-f_zoom, f_zoom]);
xlabel('Frequency (Hz)'); ylabel('PSD of a_1 (rad^2/symbol^2/Hz)');
legend({'Sim: ideal (phase based)', 'Sim: data aided (xcorr fft)', 'Sim: blind', 'Theory (Eq. 13, symbol-rate adapted)'}, 'Interpreter', 'none');
title('Timing-jitter slope PSD: raw units');
grid on;

%% Physical-units conversion (seconds and UI) and PSD via Welch's method
conv_seconds = cfg.beta_2*cfg.fiber_length*cfg.symbol_rate;      % a1 [rad/symbol] -> tau [s]
% (UI conversion: conv_seconds*cfg.symbol_rate = beta_2*fiber_length*symbol_rate^2)

tau_s_ideal = conv_seconds*a1_ideal;
tau_s_da = conv_seconds*a1_da;
tau_s_bl = conv_seconds*a1_bl;

[psd_sim_ideal_s, f_psd_s] = pwelch(tau_s_ideal - mean(tau_s_ideal), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');
[psd_sim_da_s, ~] = pwelch(tau_s_da - mean(tau_s_da), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');
[psd_sim_bl_s, ~] = pwelch(tau_s_bl - mean(tau_s_bl), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');

psd_theory_s = conv_seconds^2*theoretical_timing_jitter_psd(f_psd_s, half, sigma2_LO_symbol, cfg.symbol_rate);

%% Plot 2: physical units (seconds^2/Hz)
figure(); hold on;
plot(f_psd_s, psd_sim_ideal_s, 'LineWidth', 1.5);
plot(f_psd_s, psd_sim_da_s, 'LineWidth', 1.5);
plot(f_psd_s, psd_sim_bl_s, 'LineWidth', 1.5);
plot(f_psd_s, psd_theory_s, 'k--', 'LineWidth', 2);
set(gca, 'YScale', 'log');
xlim([-f_zoom, f_zoom]);
xlabel('Frequency (Hz)'); ylabel('PSD of \tau (s^2/Hz)');
legend({'Sim: ideal (phase based)', 'Sim: data aided (xcorr fft)', 'Sim: blind', 'Theory (Eq. 13, symbol-rate adapted)'}, 'Interpreter', 'none');
title('Timing-jitter PSD: physical units (seconds)');
grid on;

%% Sanity checks
% The theoretical PSD's main lobe (width ~ symbol_rate/half) occupies a
% tiny fraction of the full Nyquist range once half is in the thousands,
% so a single uniform trapz grid either wastes points on the flat tails
% or under-resolves the peak. Use a two-scale grid: densely sampled
% within the near-zero Taylor region (see theoretical_timing_jitter_psd),
% coarser (but still fine) elsewhere for the oscillatory far-field tail.
% This is independent of the pwelch plotting grid's resolution above.
threshold = min(1e-4, 0.1/half);
thr_Hz = threshold*cfg.symbol_rate;
f_dense = unique([linspace(-cfg.symbol_rate/2, -thr_Hz, 3e5), ...
                  linspace(-thr_Hz, thr_Hz, 5e4), ...
                  linspace(thr_Hz, cfg.symbol_rate/2, 3e5)]);
psd_theory_dense = theoretical_timing_jitter_psd(f_dense, half, sigma2_LO_symbol, cfg.symbol_rate);
var_theory_parseval = trapz(f_dense, psd_theory_dense);

var_sim_ideal = var(a1_ideal);

N = half;
K2 = (1/15*(N*(2*N+1)*(2*N^3+4*N^2+3*N+1))) / (1/9*(2*N^3+3*N^2+N)^2);
sigma_a1_theory = sqrt(K2*sigma2_LO_symbol);

fprintf('\n--- Sanity checks (ideal/genie case) ---\n');
fprintf('var(a1_ideal) [sim]              = %.6e rad^2\n', var_sim_ideal);
fprintf('trapz(theory PSD) [Parseval]     = %.6e rad^2\n', var_theory_parseval);
fprintf('std(a1_ideal) [sim]              = %.6e rad\n', std(a1_ideal));
fprintf('sigma_a1_theory [Eq. 11/12 adap.] = %.6e rad\n', sigma_a1_theory);
fprintf('relative deviation (Parseval)    = %.2f %%\n', 100*abs(var_sim_ideal-var_theory_parseval)/var_theory_parseval);
fprintf('relative deviation (std, Eq 11)  = %.2f %%\n', 100*abs(std(a1_ideal)-sigma_a1_theory)/sigma_a1_theory);

fprintf('\nvar(a1_da)   [sim] = %.6e rad^2 (estimation noise above ideal expected)\n', var(a1_da));
fprintf('var(a1_bl)   [sim] = %.6e rad^2 (estimation noise above ideal expected)\n', var(a1_bl));

function PSD = theoretical_timing_jitter_psd(f, N, sigma2_LO_symbol, fsym)
%THEORETICAL_TIMING_JITTER_PSD Symbol-rate-adapted version of Balducci et
%al. JLT 2025, Eq. (13): fsam -> fsym, sigma_pn^2 -> sigma2_LO_symbol,
%N_CD -> N (the actual half-window used by
%private/windowed_linear_fit.m). See the header comment above and the
%plan documentation for the exact substitution and its justification.
%   f    - frequency vector in Hz
%   N    - half-window width in symbols (ceil(cfg.CD_memory/2))
%   sigma2_LO_symbol - LO phase step variance at the symbol rate,
%                      2*pi*linewidth/fsym
%   fsym - symbol rate in Hz

    f_tilde = f(:)/fsym;
    A = sigma2_LO_symbol;
    B = 1/9*(2*N^3 + 3*N^2 + N)^2;

    % The Taylor branch below is only valid for N*f_tilde well below 1
    % (its quadratic correction term scales as N^2*f_tilde^2); a fixed
    % threshold like 1e-4 (as in PSD_timing_offset.m) is far too wide once
    % N is in the thousands -- it must shrink as ~1/N.
    threshold = min(1e-4, 0.1/N);
    PSD = zeros(size(f_tilde));
    is_near_zero = abs(f_tilde) < threshold;

    % Vicinity of f_tilde = 0: Taylor expansion of the peak value A/fsym
    % to avoid the 0/0 limit of the far-field formula below (the peak
    % value is A/fsym, NOT (A/B)/fsym -- PSD_timing_offset.m's calculate_
    % safe_psd avoids this bug only because it separately computes its
    % near-zero branch from an independently derived P0, rather than
    % reusing A/B as done here previously). The quadratic coefficient is
    % (4*N^2+4*N-3)/5, NOT (3*N^2+3*N-1)/5 as in PSD_timing_offset.m's
    % calculate_safe_psd (that formula is a second bug there, distinct
    % from the A/B one above -- verified by fitting the exact far-field
    % formula's own near-zero Taylor coefficient numerically for several
    % N, matching (4N^2+4N-3)/5 to within 0.2% and (3N^2+3N-1)/5 to only
    % ~33%; see Code/Derivations for the closed-form derivation).
    x_near = pi*f_tilde(is_near_zero);
    poly_approx = 1 - ((4*N^2 + 4*N - 3)/5).*x_near.^2;
    PSD(is_near_zero) = A * poly_approx / fsym;

    % Standard formula away from f_tilde = 0
    f_far = f_tilde(~is_near_zero);
    x_far = pi*f_far;
    num = 0.5*((N+1)*sin(2*N*x_far) - N*sin(2*(N+1)*x_far));
    den = sin(x_far);
    PSD(~is_near_zero) = A/B * (1./(4*den.^2)) .* (num./den.^2).^2 / fsym;
end
