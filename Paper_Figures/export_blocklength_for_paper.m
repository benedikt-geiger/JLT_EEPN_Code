%EXPORT_BLOCKLENGTH_FOR_PAPER Block-averaged EEPN distortion power sigma2bar_EEPN,l(B) of LO-PC, CPR and
%TR for several block lengths B (fig:block:ccdf; Tex_Code/tikz/blocklength_*.tex).
%
%   Simulation  TGN model on LO phase paths: EEPN distortion power averaged over non-overlapping
%               blocks; CCDFs pooled over M replications on a threshold grid fixed by the theory,
%               moments with bootstrap bands
%   Theory      CCDF: Monte Carlo of the generalized chi-square with the coarse-grid eigenvalues
%               of Abar(B); variance ratio Var{sigma2bar(B)}/Var{sigma2} exact from the ACF
%   B is given in symbols and as B/N_CD; the CSV column tags are 'inst' (B = 1) and B/N_CD.
%
%   Export: <scheme>_ccdf_simulation.csv, <scheme>_ccdf_theory.csv (Power,PowerNorm,CCDF_<tag>...),
%   <scheme>_moments.csv, <scheme>_variance_exact.csv, <scheme>_spectrum.csv (eigenvalues of
%   Abar(B), NaN padded) and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 1 min) | 'production'
switch run_profile
    case 'smoke'
        M = 6; blocks_for_largest_B = 6; num_theory_samples = 2e5; num_workers = 0;
    case 'production'
        M = 32; blocks_for_largest_B = 20; num_theory_samples = 4e5; num_workers = 2;   % worker limit of the local cluster profile
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('blocklength', run_profile);   % eepn_jlt_shared/data only for 'production'

schemes = {'LOPC', 'CPR', 'TR'};            % paper Tab. II
B_multipliers = [0.25 0.5 1 2 4 8];         % CCDFs and eigenvalues: B in multiples of N_CD (rounded on the coarse grid)
B_extra_multipliers = [16 32 64];           % additional block lengths for the moments only
N_coarse = 52;                              % coarse grid N' (even), N'_CD = N' + 1
num_grid_points = 200;
target_ccdf_depth = 1e-9;                   % the grid ends where the theoretical CCDF of B = 1 reaches this value
grid_start_fraction = 0.02;
min_hit_runs = min(10, M);                  % simulated CCDF only where at least this many replications exceed
num_bootstrap = 1000;
min_theory_hits = 20;                       % Monte Carlo theory CCDF only where at least this many draws exceed
theory_chunk_size = 2e4;

cfg = system_config('Terrestrial');         % physical system, noise-free: isolates EEPN
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 1;           % placeholder until the block lengths are known
cfg = init_parameter(cfg);
N = cfg.CD_memory;                          % paper N
N_CD = N + 1;
K = N_CD/(N_coarse + 1);                    % spectral scale factor N_CD/N'_CD
B_coarse = [1, max(round(B_multipliers*(N_coarse + 1)), 1)];
B_ccdf = [1, round(K*B_coarse(2:end))];     % B = 1: the EEPN distortion power itself
B_moments = [B_ccdf, round(B_extra_multipliers*N_CD)];
B_dense = unique([round(logspace(0, log10(100*N), 90)), B_moments]);   % exact variance ratio
tags = [{'inst'}, arrayfun(@(x) sprintf('%g', x), B_multipliers, 'UniformOutput', false)];
cfg.num_transmission_symbols = max(B_moments)*blocks_for_largest_B;
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;

num_schemes = numel(schemes);
num_ccdf = numel(B_ccdf);

%% Theory
lambda = cell(num_schemes, num_ccdf);       % coarse-grid eigenvalues of Abar(B), unscaled by sigma_ph^2
thresholds = zeros(num_grid_points, num_schemes);
variance_ratio_exact = zeros(numel(B_dense), num_schemes);
asymptote = zeros(numel(B_dense), num_schemes);
mean_exact = zeros(1, num_schemes);
mean_theory_B = nan(num_schemes, numel(B_moments));
variance_theory_B = nan(num_schemes, numel(B_moments));
ccdf_theory = nan(num_grid_points, num_schemes, num_ccdf);
rng(12345);                                 % Monte Carlo of the generalized chi-square
for s = 1:num_schemes
    A_coarse = eepn.theory.gram_matrix(schemes{s}, N_coarse);
    for j = 1:num_ccdf
        lambda{s, j} = eepn.theory.block_eigenvalues(A_coarse, K, B_coarse(j));
        mean_theory_B(s, j) = sum(lambda{s, j}*sigma2_ph);
        variance_theory_B(s, j) = 2*sum((lambda{s, j}*sigma2_ph).^2);
    end
    thresholds(:, s) = eepn.dist.saddlepoint_ccdf_grid(lambda{s, 1}, cfg, num_grid_points, target_ccdf_depth, grid_start_fraction);
    [variance_ratio_exact(:, s), asymptote(:, s), mean_exact(s)] = eepn.theory.block_variance_ratio(cfg, schemes{s}, B_dense);
    for j = 1:num_ccdf
        counts = eepn.dist.generalized_chi2_exceedance_counts(lambda{s, j}, sigma2_ph, cfg.system_noise_power, ...
            num_theory_samples, thresholds(:, s), theory_chunk_size);
        resolved = counts >= min_theory_hits;
        ccdf_theory(resolved, s, j) = counts(resolved)/num_theory_samples;
    end
end

%% Simulation
replications = eepn.sim.run_replications(@(seed) eepn.sim.block_distortion_power_statistics( ...
    cfg, schemes, B_moments, num_ccdf, seed, thresholds), M, num_workers);
ccdf_simulation = nan(num_grid_points, num_schemes, num_ccdf);
moments = cell(1, num_schemes);
for s = 1:num_schemes
    for j = 1:num_ccdf
        curve = eepn.stats.pooled_ccdf(replications.counts(:, :, s, j), replications.n(:, s, j), num_bootstrap, min_hit_runs);
        ccdf_simulation(curve.reliable, s, j) = curve.ccdf(curve.reliable);
    end
    moments{s} = eepn.stats.pooled_moments(squeeze(replications.n(:, s, :)), squeeze(replications.s1(:, s, :)), ...
                                           squeeze(replications.s2(:, s, :)), num_bootstrap);
end
longest = B_dense == B_moments(end);
for s = 1:num_schemes
    fprintf('%-4s variance ratio at B = %g N_CD: simulation %.4f, exact %.4f\n', schemes{s}, B_moments(end)/N_CD, ...
        moments{s}.variance_ratio(end, 1), variance_ratio_exact(longest, s));
end

%% Quick look (paper figures: Tex_Code/tikz/blocklength_ccdf_regimes.tex, blocklength_variance.tex)
colors = lines(num_ccdf);
figure;
for s = 1:num_schemes
    subplot(1, num_schemes, s); hold on;
    for j = 1:num_ccdf
        plot(thresholds(:, s), ccdf_simulation(:, s, j), '-', 'Color', colors(j, :));
        plot(thresholds(:, s), ccdf_theory(:, s, j), '--', 'Color', colors(j, :));
    end
    set(gca, 'YScale', 'log'); ylim([1e-4 1]); grid on;
    xlabel('Block-averaged EEPN distortion power'); ylabel('CCDF'); title(schemes{s});
end
figure; hold on;
for s = 1:num_schemes
    plot(B_dense/N_CD, variance_ratio_exact(:, s), '-', 'Color', colors(s, :));
    plot(B_dense/N_CD, asymptote(:, s), ':', 'Color', colors(s, :));
    plot(B_moments/N_CD, moments{s}.variance_ratio(:, 1), 'o', 'Color', colors(s, :));
end
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
xlabel('B / N_{CD}'); ylabel('Var\{block-averaged\} / Var\{EEPN distortion power\}');
title('solid: exact, dotted: long-block asymptote, markers: simulation');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    columns = @(prefix) strjoin(strcat(prefix, tags), ',');
    written_files = {};
    for s = 1:num_schemes
        power_columns = [thresholds(:, s), thresholds(:, s)/mean_exact(s)];
        moment_table = [B_moments(:), B_moments(:)/N_CD, moments{s}.mean, moments{s}.variance, ...
                        moments{s}.variance_ratio, mean_theory_B(s, :).', variance_theory_B(s, :).'];
        num_eigenvalues = max(cellfun(@numel, lambda(s, :)));
        eigenvalue_table = nan(num_eigenvalues, num_ccdf);
        for j = 1:num_ccdf
            eigenvalue_table(1:numel(lambda{s, j}), j) = sort(lambda{s, j}, 'descend');
        end
        eepn.io.write_csv(fullfile(out_dir, [schemes{s} '_ccdf_simulation.csv']), ['Power,PowerNorm,' columns('CCDF_')], ...
            [power_columns, squeeze(ccdf_simulation(:, s, :))]);
        eepn.io.write_csv(fullfile(out_dir, [schemes{s} '_ccdf_theory.csv']), ['Power,PowerNorm,' columns('CCDF_')], ...
            [power_columns, squeeze(ccdf_theory(:, s, :))]);
        eepn.io.write_csv(fullfile(out_dir, [schemes{s} '_moments.csv']), ...
            'L,L_over_NCD,Mean,Mean_lo,Mean_hi,Var,Var_lo,Var_hi,VarRatio,VarRatio_lo,VarRatio_hi,MeanTheoryB,VarTheoryB', moment_table);
        eepn.io.write_csv(fullfile(out_dir, [schemes{s} '_variance_exact.csv']), 'L,L_over_NCD,VarRatio,Asymptote', ...
            [B_dense(:), B_dense(:)/N_CD, variance_ratio_exact(:, s), asymptote(:, s)]);
        eepn.io.write_csv(fullfile(out_dir, [schemes{s} '_spectrum.csv']), ['Index,' columns('Mu_')], ...
            [(1:num_eigenvalues).', eigenvalue_table]);
        written_files = [written_files, strcat(schemes{s}, {'_ccdf_simulation.csv', '_ccdf_theory.csv', ...
            '_moments.csv', '_variance_exact.csv', '_spectrum.csv'})]; %#ok<AGROW>
    end
    parameters = struct('run_profile', run_profile, 'replications_M', M, 'blocks_for_largest_B', blocks_for_largest_B, ...
        'seeds', 'rng(r) for replication r; rng(12345) for the Monte Carlo theory', 'num_workers', num_workers, ...
        'schemes', {schemes}, 'B_multipliers', B_multipliers, 'B_extra_multipliers', B_extra_multipliers, ...
        'B_ccdf', B_ccdf, 'B_moments', B_moments, 'N_coarse', N_coarse, 'num_grid_points', num_grid_points, ...
        'target_ccdf_depth', target_ccdf_depth, 'min_hit_runs', min_hit_runs, 'num_bootstrap', num_bootstrap, ...
        'num_theory_samples', num_theory_samples, 'min_theory_hits', min_theory_hits, ...
        'power_norm', 'Power / exact mean EEPN distortion power (calculate_theoretical_akf)');
    summary = struct('mean_exact', mean_exact);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files, summary);
end
