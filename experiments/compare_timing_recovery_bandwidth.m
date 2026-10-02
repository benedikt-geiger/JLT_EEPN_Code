%COMPARE_TIMING_RECOVERY_BANDWIDTH Mean SNR vs. timing-recovery loop
%bandwidth: simulation vs. theory, bounded by the CPR-only and full
%TR+CPR reference cases, comparing all of timing_recovery.m's implemented
%algorithms against their own bandwidth-like parameter.
%
%   Reproduces, on the new codebase, the analysis in KnowledgeDataBase/
%   BachelorStudi/HIWI.pdf Sec. 1.1/1.2 ("Bandbreitenbegrenzung der Timing
%   Recovery") and EEPN_Timing_Recovery_Bandwidth_Remake.ipynb (its Fig. 8
%   equivalent): a timing-recovery loop of finite bandwidth f_c is
%   modeled as an ideal brick-wall filter that perfectly tracks/removes
%   timing-error spectral content below f_c and leaves everything above
%   it uncompensated:
%
%     E{sigma^2_EEPN,TE(f_c)} = E{sigma^2_EEPN,1}
%                                + (2*pi^2/3) * integral_{|f|>f_c} Phi_a1(f) df
%
%   where E{sigma^2_EEPN,1} is the perfect/oracle-TR baseline noise power
%   and Phi_a1(f) is the PSD of the (oracle) per-symbol timing-slope
%   estimate a1(l) that timing_recovery.m's 'phase_based' mode computes
%   from the true LO phase (private/windowed_linear_fit.m, window =
%   cfg.CD_memory). This is the same physical quantity as the Python
%   notebook's lin_phase_slope/mu_TR_history; working directly in a1
%   (rad/symbol) instead of a physical time delay avoids the extra
%   wavelength/dispersion conversion the notebook needed, since a
%   brick-wall filter's pass/stop decision is unaffected by a fixed
%   linear rescaling of the filtered signal. The theory curve is derived
%   once from cfg alone (see timing_error_slope_psd below) and carries no
%   Monte Carlo noise.
%
%   In addition to the idealized "brick-wall" construction, three of
%   timing_recovery.m's actually-implemented algorithms are swept over
%   their own bandwidth-like parameter and plotted (Sim only -- no
%   matching closed-form theory exists for these, unlike the brick-wall
%   model):
%     - 'blind'/'symbolsync': the real comm.SymbolSynchronizer PLL.
%       cfg.timing_recovery_blind_symbolsync_loop_bandwidth
%       (NormalizedLoopBandwidth) is a genuine, dimensionless loop
%       bandwidth; x-position = loop_bandwidth * cfg.symbol_rate (Hz).
%     - 'data_aided'/'xcorr_fft' and 'blind'/'xcorr': feedforward block
%       cross-correlation estimators with no PLL bandwidth, parametrized
%       instead by their block length. Swept and placed at a heuristic
%       "equivalent bandwidth" x-position = cfg.symbol_rate/block_length
%       (a block-based estimator that refits every block_length symbols
%       has a time resolution of that order, analogous to how a boxcar
%       moving-average filter's spectral width scales as 1/length) --
%       this is a rough, qualitative placement only, not a rigorous
%       bandwidth, and is labeled as such in the legend.
%
%   Uses run_independent_replications.m (M independent seeds, pooled
%   before averaging) rather than a single realization: a single
%   realization's error-power samples are autocorrelated over a window of
%   ~cfg.CD_memory symbols (see Code/README.md, "Ueberlappende Fenster
%   nicht als unabhaengige Stichproben fuer Unsicherheitsangaben zaehlen")
%   and drastically understate the true sampling noise. The closed-form
%   Theory curve already has zero Monte Carlo noise, so a single
%   realization's Sim value can visibly miss it at the CPR-only/full-TR+
%   CPR boundary cases even though both are computing the same quantity
%   in expectation; pooling over M replications removes that gap.
%
%   System parameters come from configs/system_config.m, as in
%   compare_compensation_schemes.m / compare_CPR_modes.m (default
%   'Terrestrial', noise-free).

clear; close all;
addpath('..'); addpath('../configs');

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters
cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = 2e5;         % Number of modulation symbols per replication

cfg.CPR_window_length = 500;                % Data-aided CPR averaging window (used internally by 'blind' TR submodes)
cfg.CPR_mode = 'phase_based';               % CPR-only reference: genie CD-memory-window average, matching
% calculate_theoretical_eigenvalues_CPR's implicit window exactly (see
% CPR.m: 'phase_based' uses movmean(Rx_phi, cfg.CD_memory+1), same window
% the CPR eigenvalue theory assumes -- 'data_aided' instead uses the
% unrelated, much shorter cfg.CPR_window_length and would compare the
% wrong thing against the theory here).
cfg.CPR_BPS_num_test_phases = 8;
cfg.block_length_SNR_evaluation = 500;      % Moving-variance window for error-power estimation

cfg.compensation_filter_taps = 20;          % One-sided FIR taps for the block FDPE filter (see timing_recovery.m)
cfg.compensation_block_length = 1000;       % Block length for the overlap-add FDPE filter
cfg.compensation_block_overlap = 0.5;      % Block overlap ratio for the overlap-add FDPE filter

cfg.timing_recovery_akf_length = 30;                          % 'xcorr_fft' one-sided lags (see compare_timing_recovery_modes.m)
cfg.timing_recovery_blind_symbolsync_damping_factor = 0.907;  % comm.SymbolSynchronizer DampingFactor
cfg.timing_recovery_blind_bps_num_test_phases = 8;          % BPS trial angles feeding blind/symbolsync & blind/xcorr's a0
cfg.timing_recovery_blind_xcorr_akf_length = 15;              % 'blind'/'xcorr' one-sided lags

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);   % >= one filter block (the overlap-add filter leaves the first/last block half empty; matters for N_CD < 500, e.g. 'ZR')
cfg.timing_recovery_blind_symbolsync_scale = 0.54*2*pi/cfg.CD_memory;  % see timing_recovery.m

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);

%% Theoretical PSD of a1(l): the windowed least-squares slope estimator
%% (private/windowed_linear_fit.m) applied to the white LO-phase
%% increments driving the Wiener process Rx_phi. Closed form derived by
%% rewriting the (zero-sum) slope kernel as a filter on the increments;
%% same family of formula as the Python notebook's psd_timing_error, but
%% evaluated directly in a1 (rad/symbol) units so no wavelength/dispersion
%% conversion factor is needed. Purely a function of cfg -- no Monte Carlo
%% noise, no dependence on any particular realization.
N = cfg.num_transmission_symbols;
freqs = (-N/2:N/2-1)/N * cfg.symbol_rate;
df = cfg.symbol_rate/N;
sigma2_LO_symbol_rate = 2*pi*cfg.linewidth/cfg.symbol_rate;
Phi_a1_raw = timing_error_slope_psd(freqs, cfg.CD_memory, cfg.symbol_rate, sigma2_LO_symbol_rate);

%% Theoretical reference lines (closed-form generalized chi-square moments).
lambda_TR = calculate_theoretical_eigenvalues_compensation(cfg, 1);
lambda_CPR = calculate_theoretical_eigenvalues_CPR(cfg);
[mean_theory_TR, ~] = calculate_theoretical_moments(lambda_TR, cfg);
[mean_theory_CPR, ~] = calculate_theoretical_moments(lambda_CPR, cfg);
mean_theory_full_TR_dB = -10*log10(mean_theory_TR + cfg.system_noise_power);
mean_theory_CPR_only_dB = -10*log10(mean_theory_CPR + cfg.system_noise_power);

% Phi_a1_raw is correct up to an overall multiplicative constant: getting
% the wavelength/dispersion conversion from a1 (rad/symbol) into the same
% physical units eq. (7)'s (2*pi^2/3) prefactor assumes is a multi-step
% derivation prone to a missed factor. Sidestep it by calibrating the
% constant against the two theoretical endpoints already computed above
% and independently cross-validated elsewhere in the codebase
% (calculate_theoretical_moments): at f_c -> 0 (no tracking at all) eq.
% (7) must reduce exactly to the CPR-only theory, and at f_c -> inf
% (perfect tracking) the offset must vanish, i.e. reduce to the full-TR
% theory. This preserves Phi_a1_raw's physically-derived shape (its
% frequency dependence) while fixing its amplitude to match those two
% independently-known boundary values.
total_raw_offset = (2*pi^2/3) * sum(Phi_a1_raw) * df;
calibration_scale = (mean_theory_CPR - mean_theory_TR) / total_raw_offset;
Phi_a1 = Phi_a1_raw * calibration_scale;

f_c_ref = cfg.symbol_rate/cfg.CD_memory;   % Hz; the transition of the slope estimator scales with R/N_CD
f_c_values = f_c_ref*logspace(-2.2, 0.8, 15);   % Hz; brackets the transition between
% the CPR-only floor and full-TR+CPR ceiling (verified for the former
% 2850 km reference, R/N_CD = 14.7 MHz: flat at the floor by 1e5 Hz = 0.007
% R/N_CD, flat at the ceiling by 1e8 Hz = 6.8 R/N_CD; the grid is now defined
% relative to R/N_CD so that it follows the system config). The FFT frequency
% resolution is symbol_rate/N (~650 kHz at cfg.num_transmission_symbols =
% 2e5), so f_c values closer together than that are indistinguishable.

mean_theory_dB = zeros(size(f_c_values));
for k = 1:numel(f_c_values)
    stopband = abs(freqs) > f_c_values(k);
    offset = (2*pi^2/3) * sum(Phi_a1(stopband)) * df;
    mean_theory_dB(k) = -10*log10(mean_theory_TR + cfg.system_noise_power + offset);
end

%% Sanity check: compare the closed-form Phi_a1(f) against a Welch PSD of
%% a simulated oracle a1(l) trajectory (single, separate realization --
%% diagnostic only, not used in any of the results below).
rng(12345);
[Rx_symbols_check, Tx_symbols_check, Rx_phi_check, Rx_symbols_up_check] = generate_received_symbols(cfg);
cfg_check = cfg; cfg_check.timing_recovery_mode = 'phase_based';
[~, ~, phase_fit_check] = timing_recovery(Rx_symbols_check, Rx_symbols_up_check, Tx_symbols_check, Rx_phi_check, cfg_check);
[Pxx_welch, f_welch] = pwelch(phase_fit_check.slope, [], [], [], cfg.symbol_rate, 'centered');
figure(); semilogy(f_welch, Pxx_welch, 'DisplayName', 'Welch PSD of simulated a1(l)'); hold on;
semilogy(freqs, Phi_a1, 'DisplayName', 'Closed-form \Phi_{a1}(f)');
xlabel('Frequency (Hz)'); ylabel('PSD'); legend(); grid on;
title('Sanity check: theoretical vs. simulated PSD of the oracle timing slope a1(l)');

%% Simulated sweeps (M independent replications, pooled before averaging).
loop_bw_values = logspace(-4, -2.5, 8);            % blind/symbolsync NormalizedLoopBandwidth -- kept
% close to the calibrated reference (9e-4): cfg.timing_recovery_blind_
% symbolsync_scale is only empirically calibrated for that one
% (loop_bandwidth, damping_factor) pair (see timing_recovery.m), and
% produces nonsensical (even negative-dB) results far outside this range.
block_length_max = max(1e4, 1.1*cfg.CD_memory);    % 1e4 symbols, extended if the CD memory is longer
xcorr_block_lengths = round(logspace(2, log10(block_length_max), 8));    % xcorr_fft block length (symbols)
blind_xcorr_block_lengths = round(logspace(2, log10(block_length_max), 8)); % blind/xcorr block length (symbols)

modes = [ ...
    arrayfun(@(f) {'brickwall', f}, f_c_values, 'UniformOutput', false), ...
    arrayfun(@(b) {'symbolsync', b}, loop_bw_values, 'UniformOutput', false), ...
    arrayfun(@(L) {'xcorr_fft', L}, xcorr_block_lengths, 'UniformOutput', false), ...
    arrayfun(@(L) {'blind_xcorr', L}, blind_xcorr_block_lengths, 'UniformOutput', false), ...
    {{'full_tr', []}}, {{'cpr_only', []}} ];

M = 5;              % Independent Monte Carlo replications
seed_offset = 100;  % Distinct from other experiments' rng(2)/build_tr_cfg seeds

tic;
rep = run_independent_replications(cfg, M, modes, @build_bandwidth_cfg, @bandwidth_sim_fn, ...
    @calculate_EEPN_distortion_power_timing_recovery, seed_offset);
fprintf('Ran M=%d independent replications (%.1f s).\n', M, toc);

n_brickwall = numel(f_c_values);
n_symbolsync = numel(loop_bw_values);
n_xcorr_fft = numel(xcorr_block_lengths);
n_blind_xcorr = numel(blind_xcorr_block_lengths);
idx_brickwall = 1:n_brickwall;
idx_symbolsync = idx_brickwall(end) + (1:n_symbolsync);
idx_xcorr_fft = idx_symbolsync(end) + (1:n_xcorr_fft);
idx_blind_xcorr = idx_xcorr_fft(end) + (1:n_blind_xcorr);
idx_full_tr = idx_blind_xcorr(end) + 1;
idx_cpr_only = idx_full_tr + 1;

pooled_mean_dB = @(idx) arrayfun(@(m) -10*log10(mean(vertcat(rep.sigma_sim{:, m}))), idx);

mean_sim_dB = pooled_mean_dB(idx_brickwall);
mean_sim_symbolsync_dB = pooled_mean_dB(idx_symbolsync);
mean_sim_xcorr_fft_dB = pooled_mean_dB(idx_xcorr_fft);
mean_sim_blind_xcorr_dB = pooled_mean_dB(idx_blind_xcorr);
mean_sim_full_TR_dB = pooled_mean_dB(idx_full_tr);
mean_sim_CPR_only_dB = pooled_mean_dB(idx_cpr_only);

fprintf('Full TR + CPR:  Sim=%.3f dB, Theory=%.3f dB\n', mean_sim_full_TR_dB, mean_theory_full_TR_dB);
fprintf('CPR only:       Sim=%.3f dB, Theory=%.3f dB\n', mean_sim_CPR_only_dB, mean_theory_CPR_only_dB);

%% Plot: mean SNR vs. TR loop bandwidth (or equivalent bandwidth).
figure(); hold on;
semilogx(f_c_values, mean_sim_dB, 'o-', 'LineWidth', 1.5, 'DisplayName', 'Sim (brick-wall/oracle)');
semilogx(f_c_values, mean_theory_dB, 's-', 'LineWidth', 1.5, 'DisplayName', 'Theory (brick-wall/oracle)');
semilogx(loop_bw_values*cfg.symbol_rate, mean_sim_symbolsync_dB, '^-', 'LineWidth', 1.5, 'DisplayName', 'Sim (blind/symbolsync, real PLL)');
semilogx(cfg.symbol_rate./xcorr_block_lengths, mean_sim_xcorr_fft_dB, 'v-', 'LineWidth', 1.5, 'DisplayName', 'Sim (xcorr\_fft, heuristic bw)');
semilogx(cfg.symbol_rate./blind_xcorr_block_lengths, mean_sim_blind_xcorr_dB, 'd-', 'LineWidth', 1.5, 'DisplayName', 'Sim (blind/xcorr, heuristic bw)');
yline(mean_sim_CPR_only_dB, 'Color', [0.85 0.65 0.1], 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'CPR only (Sim)');
yline(mean_theory_CPR_only_dB, 'Color', [0.2 0.6 0.2], 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'CPR only (Theory)');
yline(mean_sim_full_TR_dB, 'Color', [0.85 0.65 0.1], 'LineStyle', '-.', 'LineWidth', 1.5, 'DisplayName', 'Full TR + CPR (Sim)');
yline(mean_theory_full_TR_dB, 'Color', [0.2 0.6 0.2], 'LineStyle', '-.', 'LineWidth', 1.5, 'DisplayName', 'Full TR + CPR (Theory)');
set(gca, 'XScale', 'log');
xlabel('TR loop bandwidth (Hz) -- brick-wall f_c / NormalizedLoopBandwidth*symbol\_rate / symbol\_rate/block\_length');
ylabel('Mean SNR (dB)');
legend('Location', 'best', 'Interpreter', 'none');
title(sprintf('Mean SNR vs. timing-recovery bandwidth (M=%d independent replications)', M));
grid on;

%% Local functions
function Phi = timing_error_slope_psd(f, CD_memory, symbol_rate, sigma2_LO_symbol_rate)
%TIMING_ERROR_SLOPE_PSD Closed-form PSD of the windowed least-squares
%slope estimate a1(l) (private/windowed_linear_fit.m, window =
%CD_memory) applied to a Wiener process with per-symbol increment
%variance sigma2_LO_symbol_rate. f is a vector of frequencies in Hz
%(sampled at symbol_rate); f=0 is left at 0 (integrable singularity,
%excluded from every brick-wall integral used here since f_c > 0).
    Nw = CD_memory/2;
    f = f(:);
    f_tilde = f/symbol_rate;
    B = (1/9)*(2*Nw^3 + 3*Nw^2 + Nw)^2;
    s = sin(pi*f_tilde);
    term1 = 1./(4*s.^2);
    num = 0.5*((Nw+1)*sin(2*pi*f_tilde*Nw) - Nw*sin(2*pi*f_tilde*(Nw+1)));
    term2 = abs(num./s.^2).^2;
    Phi = (sigma2_LO_symbol_rate/B) .* term1 .* term2 / symbol_rate;
    Phi(f == 0) = 0;
end

function cfg_m = build_bandwidth_cfg(cfg, mode)
%BUILD_BANDWIDTH_CFG Map one {family, value} sweep-mode entry to the
%cfg fields timing_recovery.m/CPR.m actually read. cfg_m.bandwidth_family
%and cfg_m.bandwidth_f_c (brick-wall only) are read back by
%bandwidth_sim_fn below.
    cfg_m = cfg;
    cfg_m.bandwidth_family = mode{1};
    switch mode{1}
        case 'brickwall'
            cfg_m.timing_recovery_mode = 'phase_based';
            cfg_m.bandwidth_f_c = mode{2};
        case 'full_tr'
            cfg_m.timing_recovery_mode = 'phase_based';
        case 'cpr_only'
            % cfg.CPR_mode already set to 'phase_based' above.
        case 'symbolsync'
            cfg_m.timing_recovery_mode = 'blind';
            cfg_m.timing_recovery_blind_algorithm = 'symbolsync';
            cfg_m.timing_recovery_blind_symbolsync_loop_bandwidth = mode{2};
        case 'xcorr_fft'
            cfg_m.timing_recovery_mode = 'data_aided';
            cfg_m.timing_recovery_data_aided_algorithm = 'xcorr_fft';
            cfg_m.timing_recovery_xcorr_block_length = mode{2};
        case 'blind_xcorr'
            cfg_m.timing_recovery_mode = 'blind';
            cfg_m.timing_recovery_blind_algorithm = 'xcorr';
            cfg_m.timing_recovery_blind_xcorr_block_length = mode{2};
        otherwise
            error('build_bandwidth_cfg:UnknownFamily', 'Unknown mode family "%s".', mode{1});
    end
end

function sigma = bandwidth_sim_fn(Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up, cfg_m)
%BANDWIDTH_SIM_FN Run the compensation stage for one sweep-mode entry and
%return its error-power vector (run_independent_replications.m's sim_fn
%interface).
    switch cfg_m.bandwidth_family
        case 'brickwall'
            [~, ~, phase_fit] = timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg_m);
            Nn = numel(Rx_symbols);
            freqs_n = (-Nn/2:Nn/2-1)/Nn * cfg_m.symbol_rate;
            A1 = fftshift(fft(phase_fit.slope));
            A1(abs(freqs_n) > cfg_m.bandwidth_f_c) = 0;
            a1_filtered = real(ifft(ifftshift(A1)));
            Rx_symbols_TR = apply_a1_correction(Rx_symbols, phase_fit.phase_estimate, a1_filtered, phase_fit.half_window, cfg_m);
        case 'cpr_only'
            Rx_symbols_TR = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg_m);
        otherwise   % full_tr, symbolsync, xcorr_fft, blind_xcorr
            Rx_symbols_TR = timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg_m);
    end
    sigma = estimate_moving_error_power(Rx_symbols_TR, Tx_symbols, cfg_m);
end
