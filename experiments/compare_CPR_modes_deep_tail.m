%COMPARE_CPR_MODES_DEEP_TAIL Push the CPR CCDF further down (lower
%probabilities) than compare_CPR_modes_statistical.m, by dropping the
%'Sim' curves and the full Tx/channel/Rx pipeline entirely.
%
%   compare_CPR_modes_statistical.m gets its 'Model' curve from
%   generate_received_symbols.m, which builds the full signal chain
%   (QAM symbols, RRC pulse shaping, chromatic-dispersion FFTs, matched
%   filtering) just to obtain Rx_phi, the oversampled LO phase -- the
%   only thing calculate_EEPN_distortion_power_CPR.m actually needs.
%   This script generates Rx_phi directly (the same two lines
%   generate_received_symbols.m uses internally: a cumulative Wiener
%   process plus a uniform initial phase), skipping the rest of the
%   pipeline. That removes the FFT/conv cost per replication, so many
%   more independent replications and a much longer per-replication
%   symbol count become cheap, which is what lets the empirical CCDF
%   and its confidence band extend further down than before.
%
%   Only the CPR case is covered here, and only 'Model' (empirical,
%   from simulated phase-noise realizations) and 'Theory' (closed-form
%   saddlepoint, no sampling noise) are plotted -- no per-mode 'Sim'
%   curves ('phase_based'/'data_aided'/'blind'), since those need the
%   full pipeline this script deliberately avoids. See
%   compare_CPR_modes_statistical.m for the Sim comparison.
%
%   Memory note: unlike compare_CPR_modes_statistical.m (which keeps
%   every replication's raw samples in a cell array and pools them via
%   plot_ccdf_with_ci.m -- fine for modest M*N, but ~5.9 GB of raw
%   doubles at M=150/num_transmission_symbols=5e6, with a further
%   near-doubling inside plot_ccdf_with_ci.m's pooling step, causing an
%   out-of-memory error), this script never holds more than one
%   replication's raw samples at a time. It fixes a threshold grid up
%   front from the theoretical model (no need to see the data first to
%   pick a range), and per replication only accumulates counts-above-
%   threshold plus running sum/sum-of-squares -- the same trick BER
%   simulations use to reach 1e-12 without ever storing every
%   transmitted bit: a running error counter and a running total-bit
%   counter, not the bits themselves. Memory then stays flat regardless
%   of M and N; only runtime grows.

clear; close all;
addpath('..');

%% Parameters (subset of compare_CPR_modes_statistical.m: only what
%  Rx_phi generation, calculate_EEPN_distortion_power_CPR.m and the
%  theoretical CCDF need -- no modulation format or RRC/CPR-mode
%  parameters, since no symbols are ever generated here).
cfg.symbol_rate = 130e9;                    % Symbol rate in Baud
cfg.linewidth = 115e3;                      % LO linewidth in Hz
cfg.fiber_length = 6600;                    % Fiber length in km

cfg.oversampling_factor = 2;                % Oversampling factor

cfg.snr = 1300;                             % SNR in dB (effectively noise-free; isolates EEPN)

cfg.num_transmission_symbols = 5e6;         % Symbols per replication (cheap: Model-only, no pipeline)

cfg.D_cd = 23e-12/(1e-9);                   % Chromatic dispersion parameter in s/(km*m)

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);

%% Theory (computed up front: needed both as a reference curve and to
%  size the threshold grid below, so no simulated data is required to
%  pick a plotting range).
lambda_CPR = calculate_theoretical_eigenvalues_CPR(cfg);
[mean_theory, var_theory] = calculate_theoretical_moments(lambda_CPR, cfg);

%% Threshold grid (fixed up front from theory; never derived from data)
NumGridPoints = 200;
target_ccdf_depth = 1e-9;      % Grid upper bound reaches at least this deep

t_min = mean_theory*1e-4;
t_max = mean_theory + 10*sqrt(var_theory);
while calculate_theoretical_ccdf(t_max, lambda_CPR, cfg) > target_ccdf_depth
    t_max = t_max*2;
end
t_grid = logspace(log10(t_min), log10(t_max), NumGridPoints).';

%% Independent replications (Model only: direct Rx_phi generation)
M = 150;                     % Number of independent Monte Carlo replications
seed_offset = 0;             % Replication r uses rng(seed_offset + r)

discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);

ccdf_matrix = zeros(M, NumGridPoints);     % Per-replication CCDF at t_grid (for the CI band)
counts_above_total = zeros(NumGridPoints, 1);  % Pooled counts-above-threshold (for the point estimate)
total_n = 0;
total_sum = 0;
total_sumsq = 0;

tic;
for r = 1:M
    fprintf('Replication %d/%d...\n', r, M);
    rng(seed_offset + r);

    % Same phase-noise realization as generate_received_symbols.m, minus
    % the Tx/channel/Rx signal chain it also builds around it.
    Rx_delta_phi = sqrt(cfg.sigma2_LO)*randn(cfg.num_transmission_symbols*cfg.oversampling_factor, 1);
    Rx_phi = cumsum(Rx_delta_phi) + 2*pi*rand(1);

    EEPN_power = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
    sigma_r = discard(cfg.system_noise_power + EEPN_power);
    n_r = numel(sigma_r);

    counts_above_r = local_counts_above(sigma_r, t_grid);
    ccdf_matrix(r, :) = (counts_above_r / n_r).';

    counts_above_total = counts_above_total + counts_above_r;
    total_n = total_n + n_r;
    total_sum = total_sum + sum(sigma_r);
    total_sumsq = total_sumsq + sum(sigma_r.^2);
    % sigma_r/Rx_phi/EEPN_power are overwritten next iteration; nothing
    % from this replication is retained beyond the small accumulators
    % above, so peak memory stays at "one replication's worth" (tens of
    % MB) regardless of M.
end
elapsed = toc;

fprintf(['Ran M=%d independent replications (%.1f s total, %.2f s/replication).\n' ...
    'Total pooled samples: %d x (avg %.0f) = %d\n' ...
    '(these are autocorrelated within a run; only the run-to-run spread over\n' ...
    'M=%d independent replications reflects genuine statistical uncertainty --\n' ...
    'see the confidence band in the plot).\n'], ...
    M, elapsed, elapsed/M, M, total_n/M, total_n, M);

%% Mean and variance: pooled empirical (Model, from running sums) vs. theory
mean_model = total_sum/total_n;
var_model = (total_sumsq - total_sum^2/total_n) / (total_n - 1);

fprintf('Mean total power (pooled over M=%d replications): Model=%.3e, Theory=%.3e\n', ...
    M, mean_model, mean_theory);
fprintf('Variance of total power (pooled over M=%d replications): Model=%.3e, Theory=%.3e\n', ...
    M, var_model, var_theory);

% Rule-of-thumb depth at which the pooled point estimate is still backed
% by at least ~10 counts; deeper than this the curve is legitimately
% resolution-limited (0 or 1 remaining sample above threshold).
min_reliable_ccdf = 10/total_n;
fprintf('Rule-of-thumb reliable CCDF depth (10/total_n): %.3e\n', min_reliable_ccdf);

%% CCDF with confidence band across independent replications
pooled_ccdf = counts_above_total / total_n;

lo = local_percentile(ccdf_matrix, 5);
hi = local_percentile(ccdf_matrix, 95);

figure(); hold on;
band_color = [0 0 0];
valid_band = lo > 0 & hi > 0;
if any(valid_band)
    patch([t_grid(valid_band); flipud(t_grid(valid_band))], ...
        [hi(valid_band); flipud(lo(valid_band))], band_color, ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
valid_line = pooled_ccdf > 0;
semilogy(t_grid(valid_line), pooled_ccdf(valid_line), '-', 'Color', band_color, 'LineWidth', 2);

% Closed-form saddlepoint reference for the same quadratic form -- no
% Monte Carlo sampling noise, so it can be evaluated arbitrarily far
% into the tail regardless of how deep the empirical curve reaches.
t_theory = logspace(log10(t_min), log10(t_max), 500);
ccdf_theory = calculate_theoretical_ccdf(t_theory, lambda_CPR, cfg);
valid_theory = ccdf_theory > 0;
semilogy(t_theory(valid_theory), ccdf_theory(valid_theory), ':', ...
    'Color', [0.85 0 0], 'LineWidth', 1.5);

set(gca, 'YScale', 'log');
ylim([min_reliable_ccdf 1]);
xlabel('Total power (EEPN + noise)'); ylabel('CCDF');
legend({'Model', 'Theory (saddlepoint)'}, 'Interpreter', 'none');
title(sprintf('CPR: Model vs. Theory CCDF, deep tail (M=%d independent replications)', M));
grid on;

%% Local functions (streaming counting/percentile helpers)
function counts_above = local_counts_above(samples, t_grid)
%LOCAL_COUNTS_ABOVE Number of `samples` strictly greater than each
%   threshold in t_grid, i.e. P(X > t)*numel(samples) without dividing.
%   Same sort + step-function-interpolation approach as
%   plot_ccdf_with_ci.m's local_ccdf, adapted to return raw counts
%   (so callers can accumulate them across replications before dividing
%   by the pooled total) instead of a fraction of a single sample set.
    s = sort(samples(:));
    n = numel(s);

    [s_unique, ia] = unique(s, 'last');   % ia(k) = cumulative count of s <= s_unique(k)
    counts_le = interp1(s_unique, ia, t_grid, 'previous', 'extrap');
    counts_le(t_grid < s_unique(1)) = 0;
    counts_le(t_grid >= s_unique(end)) = n;

    counts_above = n - counts_le;
end

function q = local_percentile(matrix, p)
%LOCAL_PERCENTILE Column-wise percentile across rows (replications), via
%   linear interpolation between order statistics. Duplicated from
%   plot_ccdf_with_ci.m (kept local rather than touching that shared
%   file, which other compare_*_statistical.m scripts still depend on
%   with the whole-sample-array interface).
    Mrows = size(matrix, 1);
    s = sort(matrix, 1);
    if Mrows == 1
        q = s(:);
        return;
    end
    rank = (p/100)*(Mrows-1) + 1;   % 1-based fractional rank
    lo_idx = min(max(floor(rank), 1), Mrows);
    hi_idx = min(max(ceil(rank), 1), Mrows);
    frac = rank - floor(rank);
    q = s(lo_idx, :).*(1-frac) + s(hi_idx, :).*frac;
    q = q(:);
end
