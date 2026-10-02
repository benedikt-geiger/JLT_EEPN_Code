%COMPARE_CPR_MODES_DEEP_TAIL_DOWNSAMPLED Test the "downsample the phase,
%assume a higher per-step variance" idea from KnowledgeDataBase/
%BachelorStudi/HIWI.pdf ("Approximations for large N_CD", p.5) against
%the exact (non-downsampled) CPR Model and Theory.
%
%   Both the theoretical saddlepoint CCDF (calculate_theoretical_ccdf.m,
%   via calculate_theoretical_eigenvalues_CPR.m) and the empirical
%   'Model' curve (calculate_EEPN_distortion_power_CPR.m) scale with
%   cfg.CD_memory (N_CD): the theory sums over N_CD eigenvalues inside an
%   fzero root-find, once per evaluated CCDF point; the Model's
%   per-replication phase vector has length num_transmission_symbols
%   regardless of N_CD.
%
%   HIWI.pdf shows that for large N_CD, the *exact* eigenvalues
%   lambda_k = 1/(4(N_CD+1)sin^2(k*pi/(2(N_CD+1)))) depend on N_CD and
%   sigma^2 (the per-symbol Wiener increment variance) essentially only
%   through the product sigma^2*(N_CD+1) -- "we can justify speeding up
%   simulations by increasing sigma^2 and reducing the window size
%   N_CD+1 as long as sigma^2(N_CD+1) stays constant and N_CD does not
%   get so small that the approximations no longer hold."
%
%   IMPORTANT: only the *justification* for downsampling uses that
%   asymptotic formula. The eigenvalues actually used below (for both the
%   exact and the downsampled case) are always the *exact*
%   calculate_theoretical_eigenvalues_CPR.m formula, called with N_CD/D
%   instead of N_CD -- this script tests whether downsampling the phase
%   (window N_CD/D aligned as N_CD+1 = D*(N_CD_ds+1), per-step variance D*sigma^2) reproduces the
%   *exact*-eigenvalue distribution of the non-downsampled system, not
%   whether the asymptotic eigenvalue formula itself is accurate.
%
%   The downsampling is expressed purely through two cfg variants fed
%   into the existing, unmodified calculate_theoretical_eigenvalues_CPR.m
%   / calculate_theoretical_ccdf.m / calculate_theoretical_moments.m /
%   calculate_EEPN_distortion_power_CPR.m:
%     cfg_exact: CD_memory = N_CD,   symbol_rate = R
%     cfg_ds:    CD_memory = N_CD/D, symbol_rate = R/D
%   (a D-times smaller symbol_rate makes calculate_theoretical_ccdf.m's/
%   calculate_theoretical_moments.m's internal
%   sigma2_LO_symbol_rate = 2*pi*linewidth/symbol_rate exactly D times
%   larger, matching "increase sigma^2, shrink the window").
%
%   Aside (exact, not part of the downsampling approximation): the phase
%   is generated directly at each cfg's own symbol rate rather than at an
%   oversampled rate and then subsampled (as generate_received_symbols.m
%   / compare_CPR_modes_deep_tail.m do) -- summing K consecutive i.i.d.
%   Gaussian Wiener increments is *exactly* distributed as one Wiener
%   step of variance K*sigma^2 at the coarser rate (Gaussian sums are
%   exactly Gaussian), so this is a free simplification, not a second
%   approximation stacked on top of the downsampling being tested here.
%
%   Uses the same never-store-all-raw-samples streaming accumulation as
%   compare_CPR_modes_deep_tail.m (see that script for why): a threshold
%   grid fixed up front from theory, and only running counts-above-
%   threshold / sum / sum-of-squares kept across replications.

clear; close all;
addpath('..'); addpath('../configs');

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters (same physical system as compare_CPR_modes_deep_tail.m)
cfg.oversampling_factor = 2;                % Only used by init_parameter.m
cfg.num_transmission_symbols = 5e6;         % Only used by init_parameter.m (cfg.t/cfg.f sizing)

cfg = init_parameter(cfg);

%% Downsampling factor
N_CD_ds_target = 205;                       % Target effective CD memory after downsampling (the former 6600 km run used
                                            % D = 100 at CD_memory ~20545); D_target follows the CD memory of the system config
D_target = (cfg.CD_memory + 1)/(N_CD_ds_target + 1);   % Target factor
assert(D_target >= 2, ['CD_memory = %d (config "%s") is too short for a meaningful downsampling test ' ...
    '(target N_CD_ds = %d); use a config with a longer CD memory.'], cfg.CD_memory, system_name, N_CD_ds_target);
% Alignment on the window *sample count* n = N_CD+1 (CPR eigenvalues scale
% with n): N_CD+1 = D*(N_CD_ds+1), D real-valued. The naive N_CD = D*N_CD_ds
% leaves an O(1/N_CD_ds) scale bias (~+1/N_CD_ds on mean/eigenvalues, ~2x on
% the variance); this alignment reduces it to O(1/N_CD_ds^2).
N_CD_ds = round((cfg.CD_memory + 1)/D_target) - 1;
D = (cfg.CD_memory + 1)/(N_CD_ds + 1);      % Effective (real-valued) factor

cfg_exact.linewidth = cfg.linewidth;
cfg_exact.symbol_rate = cfg.symbol_rate;
cfg_exact.CD_memory = cfg.CD_memory;
cfg_exact.oversampling_factor = 1;
cfg_exact.system_noise_power = cfg.system_noise_power;

cfg_ds.linewidth = cfg.linewidth;
cfg_ds.symbol_rate = cfg.symbol_rate/D;
cfg_ds.CD_memory = N_CD_ds;
cfg_ds.oversampling_factor = 1;
cfg_ds.system_noise_power = cfg.system_noise_power;

fprintf('N_CD (exact) = %d symbols, N_CD_eff (downsampled, D=%.3f) = %d symbols\n', ...
    cfg_exact.CD_memory, D, cfg_ds.CD_memory);

%% Theory: exact eigenvalues (calculate_theoretical_eigenvalues_CPR.m,
%  unmodified) evaluated at N_CD and at N_CD/D
lambda_exact = calculate_theoretical_eigenvalues_CPR(cfg_exact);
lambda_ds = calculate_theoretical_eigenvalues_CPR(cfg_ds);

[mean_theory_exact, var_theory_exact] = calculate_theoretical_moments(lambda_exact, cfg_exact);
[mean_theory_ds, var_theory_ds] = calculate_theoretical_moments(lambda_ds, cfg_ds);

fprintf('Theory mean:     exact=%.3e, downsampled=%.3e (ratio %.4f)\n', ...
    mean_theory_exact, mean_theory_ds, mean_theory_ds/mean_theory_exact);
fprintf('Theory variance: exact=%.3e, downsampled=%.3e (ratio %.4f)\n', ...
    var_theory_exact, var_theory_ds, var_theory_ds/var_theory_exact);

%% Threshold grid (fixed up front from the exact theory; shared by both
%  the exact and downsampled Model/Theory curves so they are directly
%  comparable)
NumGridPoints = 200;
target_ccdf_depth = 1e-9;

t_min = mean_theory_exact*1e-4;
t_max = mean_theory_exact + 10*sqrt(var_theory_exact);
while calculate_theoretical_ccdf(t_max, lambda_exact, cfg_exact) > target_ccdf_depth
    t_max = t_max*2;
end
t_grid = logspace(log10(t_min), log10(t_max), NumGridPoints).';

t_theory = logspace(log10(t_min), log10(t_max), 500);

%% Theory timing comparison (the concrete "no longer scales with N_CD" check)
tic;
ccdf_theory_exact = calculate_theoretical_ccdf(t_theory, lambda_exact, cfg_exact);
t_elapsed_exact = toc;

tic;
ccdf_theory_ds = calculate_theoretical_ccdf(t_theory, lambda_ds, cfg_ds);
t_elapsed_ds = toc;

fprintf(['Theory CCDF evaluation (%d points): exact (N_CD=%d) %.3f s, ' ...
    'downsampled (N_CD=%d) %.3f s -- %.1fx faster\n'], ...
    numel(t_theory), cfg_exact.CD_memory, t_elapsed_exact, ...
    cfg_ds.CD_memory, t_elapsed_ds, t_elapsed_exact/t_elapsed_ds);

%% Model: exact reference (modest, just for validation) and downsampled
%  main run (same nominal M/num_transmission_symbols as the 165 s run in
%  compare_CPR_modes_deep_tail.m, now far cheaper thanks to downsampling;
%  M_main/the nominal symbol count can be pushed much further from here).
M_ref = 30;
N_ref = 2e6;

M_main = 150;
N_main_nominal = 5e6;
N_main_native = ceil(N_main_nominal/D);

fprintf('\nExact reference run (M=%d, N=%d)...\n', M_ref, N_ref);
tic;
rep_exact = run_streaming_replications(cfg_exact, M_ref, N_ref, t_grid, 0);
fprintf('  done in %.1f s.\n', toc);

fprintf('Downsampled main run (M=%d, N_nominal=%d -> N_native=%d)...\n', ...
    M_main, N_main_nominal, N_main_native);
tic;
rep_ds = run_streaming_replications(cfg_ds, M_main, N_main_native, t_grid, 1000);
fprintf('  done in %.1f s.\n', toc);

%% Mean/variance: Model (exact, downsampled) vs. Theory (exact, downsampled)
mean_model_exact = rep_exact.total_sum/rep_exact.total_n;
var_model_exact = (rep_exact.total_sumsq - rep_exact.total_sum^2/rep_exact.total_n) / (rep_exact.total_n - 1);
mean_model_ds = rep_ds.total_sum/rep_ds.total_n;
var_model_ds = (rep_ds.total_sumsq - rep_ds.total_sum^2/rep_ds.total_n) / (rep_ds.total_n - 1);

fprintf('\nMean total power:     exact Model=%.3e, exact Theory=%.3e, downsampled Model=%.3e, downsampled Theory=%.3e\n', ...
    mean_model_exact, mean_theory_exact, mean_model_ds, mean_theory_ds);
fprintf('Variance total power: exact Model=%.3e, exact Theory=%.3e, downsampled Model=%.3e, downsampled Theory=%.3e\n', ...
    var_model_exact, var_theory_exact, var_model_ds, var_theory_ds);

min_reliable_ccdf_exact = 10/rep_exact.total_n;
min_reliable_ccdf_ds = 10/rep_ds.total_n;
fprintf('Rule-of-thumb reliable CCDF depth (10/total_n): exact=%.3e, downsampled=%.3e\n', ...
    min_reliable_ccdf_exact, min_reliable_ccdf_ds);

%% Plot: exact Model+Theory (reference) vs. downsampled Model+Theory
pooled_ccdf_exact = rep_exact.counts_above_total / rep_exact.total_n;
pooled_ccdf_ds = rep_ds.counts_above_total / rep_ds.total_n;

lo_exact = local_percentile(rep_exact.ccdf_matrix, 5);
hi_exact = local_percentile(rep_exact.ccdf_matrix, 95);
lo_ds = local_percentile(rep_ds.ccdf_matrix, 5);
hi_ds = local_percentile(rep_ds.ccdf_matrix, 95);

figure(); hold on;

color_exact = [0.5 0.5 0.5];
color_ds = [0 0 0];

valid_band = lo_exact > 0 & hi_exact > 0;
if any(valid_band)
    patch([t_grid(valid_band); flipud(t_grid(valid_band))], ...
        [hi_exact(valid_band); flipud(lo_exact(valid_band))], color_exact, ...
        'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
valid_line = pooled_ccdf_exact > 0;
semilogy(t_grid(valid_line), pooled_ccdf_exact(valid_line), '-', 'Color', color_exact, 'LineWidth', 1.5);

valid_theory = ccdf_theory_exact > 0;
semilogy(t_theory(valid_theory), ccdf_theory_exact(valid_theory), ':', 'Color', color_exact, 'LineWidth', 1.5);

valid_band = lo_ds > 0 & hi_ds > 0;
if any(valid_band)
    patch([t_grid(valid_band); flipud(t_grid(valid_band))], ...
        [hi_ds(valid_band); flipud(lo_ds(valid_band))], color_ds, ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
valid_line = pooled_ccdf_ds > 0;
semilogy(t_grid(valid_line), pooled_ccdf_ds(valid_line), '-', 'Color', color_ds, 'LineWidth', 2);

valid_theory = ccdf_theory_ds > 0;
semilogy(t_theory(valid_theory), ccdf_theory_ds(valid_theory), '--', 'Color', [0.85 0 0], 'LineWidth', 1.5);

set(gca, 'YScale', 'log');
ylim([min(min_reliable_ccdf_exact, min_reliable_ccdf_ds) 1]);
xlabel('Total power (EEPN + noise)'); ylabel('CCDF');
legend({'Model (exact, D=1)', 'Theory (exact, D=1)', ...
    sprintf('Model (downsampled, D=%.3f)', D), sprintf('Theory (downsampled, D=%.3f)', D)}, ...
    'Interpreter', 'none', 'Location', 'southwest');
title(sprintf('CPR: downsampled-phase approximation, D=%.3f (N_{CD}=%d \\rightarrow %d)', ...
    D, cfg_exact.CD_memory, cfg_ds.CD_memory));
grid on;

%% Local functions
function rep = run_streaming_replications(cfg_x, M, N_native, t_grid, seed_offset)
%RUN_STREAMING_REPLICATIONS Generate M independent replications of
%   N_native phase samples directly at cfg_x.symbol_rate (no oversampled
%   generation/subsampling -- see file header), compute
%   calculate_EEPN_distortion_power_CPR with cfg_x's (possibly
%   downsampled) CD_memory, and accumulate counts-above-t_grid plus
%   running sum/sum-of-squares without ever retaining raw samples across
%   replications (see compare_CPR_modes_deep_tail.m for why this matters
%   at large M/N_native).
    NumGridPoints = numel(t_grid);
    sigma2_step = 2*pi*cfg_x.linewidth/cfg_x.symbol_rate;
    discard = 2*cfg_x.CD_memory;

    rep.ccdf_matrix = zeros(M, NumGridPoints);
    rep.counts_above_total = zeros(NumGridPoints, 1);
    rep.total_n = 0;
    rep.total_sum = 0;
    rep.total_sumsq = 0;

    for r = 1:M
        rng(seed_offset + r);

        Rx_delta_phi = sqrt(sigma2_step)*randn(N_native, 1);
        Rx_phi = cumsum(Rx_delta_phi) + 2*pi*rand(1);

        EEPN_power = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg_x);
        sigma_r = cfg_x.system_noise_power + EEPN_power(discard+1:end-discard);
        n_r = numel(sigma_r);

        counts_above_r = local_counts_above(sigma_r, t_grid);
        rep.ccdf_matrix(r, :) = (counts_above_r / n_r).';

        rep.counts_above_total = rep.counts_above_total + counts_above_r;
        rep.total_n = rep.total_n + n_r;
        rep.total_sum = rep.total_sum + sum(sigma_r);
        rep.total_sumsq = rep.total_sumsq + sum(sigma_r.^2);
    end
end

function counts_above = local_counts_above(samples, t_grid)
%LOCAL_COUNTS_ABOVE Number of `samples` strictly greater than each
%   threshold in t_grid. Same approach as
%   compare_CPR_modes_deep_tail.m's local_counts_above (duplicated
%   locally; see that file for the derivation).
    s = sort(samples(:));
    n = numel(s);

    [s_unique, ia] = unique(s, 'last');
    counts_le = interp1(s_unique, ia, t_grid, 'previous', 'extrap');
    counts_le(t_grid < s_unique(1)) = 0;
    counts_le(t_grid >= s_unique(end)) = n;

    counts_above = n - counts_le;
end

function q = local_percentile(matrix, p)
%LOCAL_PERCENTILE Column-wise percentile across rows (replications).
%   Duplicated from plot_ccdf_with_ci.m / compare_CPR_modes_deep_tail.m
%   (kept local rather than touching those shared files).
    Mrows = size(matrix, 1);
    s = sort(matrix, 1);
    if Mrows == 1
        q = s(:);
        return;
    end
    rank = (p/100)*(Mrows-1) + 1;
    lo_idx = min(max(floor(rank), 1), Mrows);
    hi_idx = min(max(ceil(rank), 1), Mrows);
    frac = rank - floor(rank);
    q = s(lo_idx, :).*(1-frac) + s(hi_idx, :).*frac;
    q = q(:);
end
