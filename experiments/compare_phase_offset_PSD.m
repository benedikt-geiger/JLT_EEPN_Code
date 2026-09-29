%COMPARE_PHASE_OFFSET_PSD Compare the simulated PSD of the EEPN-induced
%phase-offset residual (phase_based, data_aided, and blind CPR) against a
%theoretical PSD derived analogously to Balducci et al., "Modeling the
%Impact of Equalization-Enhanced Phase Noise on DSP in Optical Coherent
%Receivers", JLT 2025 (KnowledgeDataBase/Paper/Balduci_jlt.pdf).
%
%   Reference parameters follow the ECOC26 system model, identical to
%   ../compare_compensation_schemes.m ("Konventionelles Setup").
%
%   The paper's theta_k (Eq. 5) is the "EEPN-induced carrier phase noise"
%   -- a boxcar moving average of the LO phase noise phi over a window of
%   width 2*N_CD+1 -- but the paper only gives variance comparisons for
%   it (Eq. 16-17), not a closed-form PSD like it does for the timing
%   jitter (Eq. 13). This script instead analyzes the RESIDUAL
%   r = phi - theta (the phase noise left over after removing that
%   moving average, i.e. the phase error remaining after CPR-style
%   compensation), and derives its PSD analogously to Eq. 13's own
%   derivation method (Appendix C): theta is a boxcar/Dirichlet-kernel
%   filter applied to phi, so
%     H_theta(f_tilde) = sin((2N+1)*pi*f_tilde) / ((2N+1)*sin(pi*f_tilde))
%     PSD_r(f_tilde) = |1 - H_theta(f_tilde)|^2 * PSD_phi(f_tilde)
%   with PSD_phi(f_tilde) = sigma_pn^2 / (4*sin(pi*f_tilde)^2) the same
%   Wiener-process PSD building block validated (via brute force against
%   the true DFT of the windowed-fit filter) in compare_timing_jitter_
%   PSD.m. As in that script, our codebase downsamples phi to the symbol
%   rate BEFORE windowing (private/windowed_linear_fit.m, CPR.m), so this
%   is evaluated with fsym (not fsam) and N = half = ceil(cfg.CD_memory/
%   2), sigma_pn^2 -> sigma2_LO_symbol = 2*pi*linewidth/fsym throughout --
%   see theoretical_phase_offset_psd below and the plan documentation for
%   the full derivation, including the near-zero Taylor branch (needed
%   for the same catastrophic-cancellation reason as in Eq. 13, just
%   because 1-H_theta(0)=0 here instead of H_slope(0)=0 there).
%
%   Unlike the timing jitter, phi and theta are both already in radians,
%   so no beta_2/fiber_length conversion to physical (seconds) units
%   applies here -- everything stays in rad^2/Hz.
%
%   Code/CPR.m (not timing_recovery.m) is the right function here: its
%   three cfg.CPR_mode options directly return phase_est = theta_hat for
%   phase_based (exact movmean(Rx_phi_symbols, cfg.CD_memory+1) = Eq. 5),
%   data_aided (IDR average over the much shorter cfg.CPR_window_length),
%   and blind (blind_phase_search + resolve_phase_ambiguity) -- no
%   private/ function access needed, unlike a per-algorithm phase_symbols
%   signal would have required.

clear; close all;
addpath('..');

rng(1);

%% Parameters ("Konventionelles Setup", see ../compare_compensation_schemes.m)
cfg.symbol_rate = 130e9;                    % Symbol rate in Baud
cfg.linewidth = 115e3;                      % LO linewidth in Hz
cfg.fiber_length = 2850;                    % Fiber length in km

cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.snr = 1300;                             % SNR in dB (effectively noise-free; isolates EEPN)

cfg.num_transmission_symbols = 2e6;         % Number of modulation symbols (raised vs. the 2e5
% default in compare_compensation_schemes.m for adequate PSD frequency
% resolution/averaging; start smaller for a fast sanity run if needed).

cfg.D_cd = 23e-12/(1e-9);                   % Chromatic dispersion parameter in s/(km*m)

cfg.CPR_mode = 'phase_based';               % overwritten per case below
cfg.CPR_window_length = 500;                % Averaging window for CPR_mode = 'data_aided', in symbols
cfg.CPR_BPS_num_test_phases = 32;           % Trial angles for CPR_mode = 'blind' (blind_phase_search.m)

cfg = init_parameter(cfg);

half = ceil(cfg.CD_memory/2);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;

% Step variance of the LO phase Wiener process AT THE SYMBOL RATE, i.e.
% after downsampling by cfg.oversampling_factor -- NOT cfg.sigma2_LO,
% which is the oversampled-rate step variance used to generate Rx_phi.
sigma2_LO_symbol = 2*pi*cfg.linewidth/cfg.symbol_rate;

fprintf('CD_memory = %d symbols, half-window = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, half, cfg.discard_symbols_analysis);

%% Transmitter, channel and receiver front end
[Rx_symbols, Tx_symbols, Rx_phi, ~] = generate_received_symbols(cfg);

Rx_phi_symbols = Rx_phi(1:cfg.oversampling_factor:end);
discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);

%% Simulated phase-offset residual r = phi - theta_hat (rad) for three cases
% theta_hat from 'data_aided'/'blind' comes out of angle(...), wrapped to
% (-pi,pi], while Rx_phi_symbols is the unwrapped Wiener-process phase --
% naively subtracting the two produces spurious +-2*pi jumps whenever the
% true phase and the wrapped estimate sit on opposite sides of the branch
% cut (observed: ~11% of samples, inflating the raw variance ~1000x).
% Wrapping the difference into (-pi,pi] is also the physically correct
% quantity: no real receiver ever recovers phase beyond modulo 2*pi
% either. 'phase_based' theta is itself unwrapped (a plain movmean of
% Rx_phi), so this wrap is a no-op there.
wrap = @(x) angle(exp(1j*x));

cfg_ideal = cfg;
cfg_ideal.CPR_mode = 'phase_based';
[~, theta_ideal] = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg_ideal);
r_ideal = discard(wrap(Rx_phi_symbols(:) - theta_ideal(:)));

cfg_da = cfg;
cfg_da.CPR_mode = 'data_aided';
[~, theta_da] = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg_da);
r_da = discard(wrap(Rx_phi_symbols(:) - theta_da(:)));

cfg_bl = cfg;
cfg_bl.CPR_mode = 'blind';
[~, theta_bl] = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg_bl);
r_bl = discard(wrap(Rx_phi_symbols(:) - theta_bl(:)));

%% Simulated PSD via Welch's method (rad^2/Hz), at fs = symbol_rate
% Same window/resolution recipe validated in compare_timing_jitter_PSD.m:
% a Kaiser(beta=12) window with segment length scaled to half keeps both
% leakage and resolution under control. PSD_r is a gentler function than
% the timing-jitter PSD (no deep, closely-spaced nulls -- the Dirichlet
% kernel underlying theta_hat only reaches its peak value at f_tilde=0),
% but reusing the same recipe costs nothing and avoids re-deriving it.
window_length = min(60*half, floor(length(r_ideal)/4));
noverlap = floor(window_length/2);
nfft = 4*window_length;
psd_window = kaiser(window_length, 12);

[psd_sim_ideal, f_psd] = pwelch(r_ideal - mean(r_ideal), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');
[psd_sim_da, ~] = pwelch(r_da - mean(r_da), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');
[psd_sim_bl, ~] = pwelch(r_bl - mean(r_bl), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');

%% Theoretical PSD, symbol-rate-adapted derivation (see header comment)
psd_theory = theoretical_phase_offset_psd(f_psd, half, sigma2_LO_symbol, cfg.symbol_rate);

%% Reference: PSD of the raw (uncompensated) LO phase noise itself
% This is "Baustein A" of the derivation (see Code/Derivations/psd_
% derivations.tex): S_phi(f_tilde) = sigma_pn^2/(4*sin(pi*f_tilde)^2),
% i.e. the PSD phi itself would have with NO phase-offset compensation at
% all. Plotting it alongside S_r shows directly how much of the raw laser
% phase noise is removed by theta (the gap between the two curves) versus
% how much remains as EEPN-induced residual after compensation -- the two
% curves must coincide for f_tilde >> 1/(2*half+1) (Schritt II.9: theta's
% averaging window has no effect that far out) and diverge sharply near
% f=0 (theta removes essentially all of the low-frequency/DC content).
% Diverges at f=0 itself (the Wiener process's own non-stationarity, see
% the footnote on Eq. 6 in Code/Derivations/psd_derivations.tex) -- this
% is expected, not a bug; MATLAB emits a harmless divide-by-zero warning
% for the exact f=0 sample.
Rx_phi_trimmed = discard(Rx_phi_symbols(:));
[psd_sim_phi, ~] = pwelch(Rx_phi_trimmed - mean(Rx_phi_trimmed), psd_window, noverlap, nfft, cfg.symbol_rate, 'centered');
psd_theory_phi = sigma2_LO_symbol ./ (4*sin(pi*f_psd/cfg.symbol_rate).^2) / cfg.symbol_rate;

% Anchor frequency (the boxcar filter's own resolution scale, symbol_rate
% /(2*half), same scale as the timing-jitter PSD's null spacing) used
% only to pick a sensible x-axis zoom range for plotting: PSD_r rises
% from 0 at f=0 to a plateau (the raw, unfiltered LO phase-noise PSD)
% over roughly this scale.
f_anchor = cfg.symbol_rate/(2*half);
f_zoom = 50*f_anchor;

%% Plot: phase-offset residual PSD (rad^2/Hz), with the raw LO phase-noise
%% PSD plotted alongside as a reference for "how much disturbance is there
%% in total" vs. "how much of it is EEPN-induced residual after compensation"
figure(); hold on;
plot(f_psd, psd_sim_phi, 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5);
plot(f_psd, psd_theory_phi, '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.5);
plot(f_psd, psd_sim_ideal, 'LineWidth', 1.5);
plot(f_psd, psd_sim_da, 'LineWidth', 1.5);
plot(f_psd, psd_sim_bl, 'LineWidth', 1.5);
plot(f_psd, psd_theory, 'k--', 'LineWidth', 2);
set(gca, 'YScale', 'log');
xlim([-f_zoom, f_zoom]);
xlabel('Frequency (Hz)'); ylabel('PSD (rad^2/Hz)');
legend({'Sim: rohes Phasenrauschen \phi (unkompensiert)', 'Theorie: rohes Phasenrauschen', ...
    'Sim: ideal (phase based)', 'Sim: data aided (IDR)', 'Sim: blind', ...
    'Theorie: Residuum (symbol-rate adapted)'}, 'Interpreter', 'tex', 'Location', 'southoutside');
title('EEPN-induced phase-offset residual PSD vs. rohes Phasenrauschen');
grid on;

%% Sanity checks
% PSD_r has no deep nulls (unlike the timing-jitter PSD), so a single
% moderately dense grid suffices -- still split at the near-zero Taylor
% boundary for consistency with compare_timing_jitter_PSD.m's approach.
threshold = min(1e-4, 0.1/half);
thr_Hz = threshold*cfg.symbol_rate;
f_dense = unique([linspace(-cfg.symbol_rate/2, -thr_Hz, 2e5), ...
                  linspace(-thr_Hz, thr_Hz, 2e4), ...
                  linspace(thr_Hz, cfg.symbol_rate/2, 2e5)]);
psd_theory_dense = theoretical_phase_offset_psd(f_dense, half, sigma2_LO_symbol, cfg.symbol_rate);
var_theory_parseval = trapz(f_dense, psd_theory_dense);

var_sim_ideal = var(r_ideal);

fprintf('\n--- Sanity checks (ideal/phase_based case) ---\n');
fprintf('var(r_ideal) [sim]           = %.6e rad^2\n', var_sim_ideal);
fprintf('trapz(theory PSD) [Parseval] = %.6e rad^2\n', var_theory_parseval);
fprintf('relative deviation           = %.2f %%\n', 100*abs(var_sim_ideal-var_theory_parseval)/var_theory_parseval);

fprintf('\nvar(r_da) [sim] = %.6e rad^2 (CPR_window_length=%d, much shorter than 2*half+1=%d -- not a 1:1 theory match)\n', ...
    var(r_da), cfg.CPR_window_length, 2*half+1);
fprintf('var(r_bl) [sim] = %.6e rad^2 (blind phase search, no explicit 2N+1 window -- not a 1:1 theory match)\n', var(r_bl));

function PSD = theoretical_phase_offset_psd(f, N, sigma2_LO_symbol, fsym)
%THEORETICAL_PHASE_OFFSET_PSD PSD of r = phi - theta, where theta is a
%boxcar moving average of phi over a window of width 2*N+1 (Balducci et
%al. JLT 2025, Eq. 5, adapted to our symbol-rate-downsampled windowing --
%see the header comment above and the plan documentation for the
%derivation, including why fsym/sigma2_LO_symbol/N replace the paper's
%fsam/sigma_pn^2/N_CD).
%   f    - frequency vector in Hz
%   N    - half-window width in symbols (ceil(cfg.CD_memory/2))
%   sigma2_LO_symbol - LO phase step variance at the symbol rate,
%                      2*pi*linewidth/fsym
%   fsym - symbol rate in Hz

    f_tilde = f(:)/fsym;
    A = sigma2_LO_symbol;

    % H_theta(f_tilde) -> 1 as f_tilde -> 0, so "1 - H_theta" directly
    % subtracts two near-equal O(1) numbers there -- the opposite failure
    % mode from compare_timing_jitter_PSD.m's near-zero branch, but the
    % same numerical remedy: a Taylor expansion, valid only for
    % N*f_tilde well below 1, so the threshold must shrink as ~1/N.
    threshold = min(1e-4, 0.1/N);
    PSD = zeros(size(f_tilde));
    is_near_zero = abs(f_tilde) < threshold;

    % 1 - H_theta(f_tilde) ~= (2/3)*N*(N+1)*(pi*f_tilde)^2 for small
    % f_tilde (second-order Taylor expansion of the Dirichlet kernel);
    % PSD_r(0) = 0 exactly (removing the local mean removes all DC
    % content), rising quadratically away from it.
    x_near = pi*f_tilde(is_near_zero);
    one_minus_H_near = (2/3)*N*(N+1)*x_near.^2;
    PSD(is_near_zero) = one_minus_H_near.^2 .* A ./ (4*x_near.^2) / fsym;

    % Standard formula away from f_tilde = 0
    f_far = f_tilde(~is_near_zero);
    x_far = pi*f_far;
    H_theta = sin((2*N+1)*x_far) ./ ((2*N+1)*sin(x_far));
    PSD(~is_near_zero) = (1 - H_theta).^2 .* A ./ (4*sin(x_far).^2) / fsym;
end
