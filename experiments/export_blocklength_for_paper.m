%EXPORT_BLOCKLENGTH_FOR_PAPER Block-length impact on the EEPN distortion
%power (LO-PC, CPR, timing recovery), simulation (TGN model) vs. theory,
%exported as CSV for the paper figures in Tex_Code/tikz/ (blocklength_ccdf.tex,
%blocklength_variance.tex).
%
%   Same experiment as compare_blocklength_TGN_cases.m (see there for the
%   theory/simulation set-up and the downsampling alignment), restructured
%   for the paper:
%     * the simulated CCDFs are accumulated per replication on a fixed
%       threshold grid (counts above threshold, never the raw samples), so
%       memory stays flat and a reliability cut can be applied
%       (compare_compensation_schemes_deep_tail.m);
%     * moments (mean, variance, variance ratio to L = 1) carry a bootstrap
%       interval over the independent replications and are simulated for
%       longer blocks (up to 64 N_CD) than the CCDFs (up to 8 N_CD), so that
%       the 1/L decay of the variance becomes visible;
%     * the variance theory is given in exact form for a dense L grid up to
%       100 N_CD, from the exact AKF of the instantaneous power
%       (calculate_theoretical_akf.m): Var{block mean} = C(0)*V(L),
%       V(L) = 1/L^2 sum_{|i|<L} (L-|i|) C(i)/C(0), C = Phi - mu^2
%       (Tex_Code/tex_files/07_simulation_results.tex, eq. variance:block_averaged),
%       together with the asymptote V(L) -> gamma_0/(C(0) L), gamma_0 =
%       sum_{|i|<N_CD} C(i) (eq. variance:long_block).
%
%   Block lengths are given as L in symbols and as L_over_NCD = L/N_CD with N_CD = cfg.CD_memory + 1
%   (the paper's N_CD, the number of phase samples in the CD window; the paper calls the block length B).
%
%   Export (wide CSV, comma-separated, header line) per case LOPC, CPR, TR to
%   Tex_Code/data/blocklength/ (profile 'production') or to the temp folder:
%     <case>_ccdf_simulation.csv   Power,PowerNorm,CCDF_inst,CCDF_<m1>,...
%                                  (m = L/N_CD; inst = L = 1; PowerNorm = Power/theoretical mean)
%     <case>_ccdf_theory.csv       same columns; Monte Carlo of the generalized
%                                  chi-square of the downsampled B (nan where unresolved)
%     <case>_moments.csv           one row per simulated block length (incl. L = 1)
%     <case>_variance_exact.csv    L,L_over_NCD,VarRatio,Asymptote  (exact theory, dense L grid)
%     <case>_spectrum.csv          Index,Mu_inst,Mu_<m1>,...  eigenvalues of B (nan padded)
%     run_parameters.txt
%   Simulated CCDF entries are nan where fewer than min_hit_reps independent
%   replications still contain an exceedance.

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk (.mat in Code/results/, CSV in Tex_Code/data/)? Default false: a plain run
% only computes, prints and plots. Set to true deliberately for a (re-)export.
save_results = false;
if strcmp(getenv('EEPN_BLOCKLENGTH_SAVE'), '1')    % same switch for matlab -batch runs
    save_results = true;
end

% 'smoke' (about 1 min) | 'production'. Environment variable EEPN_BLOCKLENGTH_PROFILE, default 'smoke'.
profile_name = getenv('EEPN_BLOCKLENGTH_PROFILE');
if isempty(profile_name)
    profile_name = 'smoke';
end
switch profile_name
    case 'smoke'
        M = 6;                                  % Independent replications
        blocksForLargestL = 6;                  % Blocks per replication for the largest L
        numTheorySamples = 2e5;                 % Monte Carlo draws of the generalized chi-square
        num_workers = 0;                        % 0 = sequential on the client
    case 'production'
        M = 32;
        blocksForLargestL = 20;
        numTheorySamples = 4e5;
        num_workers = -1;                       % -1 = choose from available memory
    otherwise
        error('Unknown profile_name "%s".', profile_name);
end

%% System configuration
system_name = 'Terrestrial';                % see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN)

%% Parameters (same as compare_blocklength_TGN_cases.m)
cfg.oversampling_factor = 2;
cfg.compensation_order = 1;                 % Timing recovery = order-1 adaptive filtering

cases = {'LO', 'CPR', 'TR'};
case_files = {'LOPC', 'CPR', 'TR'};
L_multipliers = [0.25 0.5 1 2 4 8];         % CCDF/spectra: block length in multiples of CD_memory (coarse-grid rounded)
L_extra_multipliers = [16 32 64];           % additional block lengths for the moments only (no downsampled theory)
seed_offset = 0;
N_ds = 52;                                  % Coarse N_CD (even); n_ds = N_ds+1
theoryChunkSize = 2e4;
NumGridPoints = 200;
target_ccdf_depth = 1e-9;
min_hit_reps = min(10, M);                  % Reliability: replications with an exceedance
num_bootstrap = 1000;

cfg.num_transmission_symbols = 1;
cfg = init_parameter(cfg);
assert(mod(N_ds, 2) == 0, 'N_ds must be even (LO-PC).');
N = cfg.CD_memory;                          % number of phase increments in the CD window (cfg.CD_memory)
N_CD = N + 1;                               % number of phase samples in the CD window (paper notation, Tex_Code/notation.tex)

%% Coarse grid and block lengths (shared by theory and simulation)
n_ds = N_ds + 1;
K_ds = (N + 1)/n_ds;
L_ds_list = max(round(L_multipliers*n_ds), 1);
L_list = round(K_ds*L_ds_list);                              % CCDF block lengths
L_var_list = [L_list, round(L_extra_multipliers*(N + 1))];   % moments block lengths (superset)
sigma2_sym = 2*pi*cfg.linewidth/cfg.symbol_rate;
tags = [{'inst'}, arrayfun(@(x) sprintf('%g', x), L_multipliers, 'UniformOutput', false)];

cfg.num_transmission_symbols = max(L_var_list)*blocksForLargestL;
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;

fprintf('Profile "%s": N_CD = %d (cfg.CD_memory = %d), N_ds = %d, K_ds = %.3f\n', profile_name, N_CD, N, N_ds, K_ds);
fprintf('L_ds_list = %s -> L_list = %s, L_var_list = %s\n', mat2str(L_ds_list), mat2str(L_list), mat2str(L_var_list));
fprintf('M = %d replications of %d symbols\n', M, cfg.num_transmission_symbols);

nC = numel(cases);
nL = numel(L_list);
nLv = numel(L_var_list);

%% Theory: eigenvalues of the downsampled B, per case and L, and the threshold grid
mu_L = cell(nC, nL + 1);                    % column 1: L = 1 (instantaneous)
t_grid = zeros(NumGridPoints, nC);
tic;
for c = 1:nC
    A_ds = build_A(cases{c}, N_ds);
    mu_L{c, 1} = clean_eigs(K_ds*eig(build_B_block(A_ds, N_ds, 1)));
    for i = 1:nL
        mu_L{c, i+1} = clean_eigs(K_ds*eig(build_B_block(A_ds, N_ds, L_ds_list(i))));
    end
    lam = mu_L{c, 1}*sigma2_sym;
    mean_th = sum(lam); var_th = 2*sum(lam.^2);
    t_max = mean_th + 10*sqrt(var_th);
    while calculate_theoretical_ccdf(t_max, mu_L{c, 1}.', cfg) > target_ccdf_depth
        t_max = t_max*2;
    end
    t_grid(:, c) = linspace(0.02*mean_th, t_max, NumGridPoints).';
end
fprintf('Downsampled eigenvalues of B: %.1f s\n', toc);

%% Theory: exact variance ratio V(L) from the exact AKF (no downsampling)
L_dense = unique(round(logspace(0, log10(100*N), 90)));
L_dense = unique([L_dense, L_var_list]);
var_ratio_exact = zeros(numel(L_dense), nC);
asymptote = zeros(numel(L_dense), nC);
mean_exact = zeros(1, nC);
scheme_names = {'LO_phase_cancellation', 'CPR', 'full_compensation'};
tic;
for c = 1:nC
    lags = 0:N-1;
    [akf, mu_c] = calculate_theoretical_akf(lags, cfg, scheme_names{c});
    C = akf - mu_c^2;                       % autocovariance C(0..N-1); C(i) = 0 for i >= N
    mean_exact(c) = mu_c;
    gamma0 = C(1) + 2*sum(C(2:end));        % sum over all lags
    for k = 1:numel(L_dense)
        L = L_dense(k);
        i = 1:min(L-1, N-1);
        var_ratio_exact(k, c) = (L*C(1) + 2*sum((L - i).*C(i + 1)))/L^2/C(1);
        asymptote(k, c) = gamma0/(C(1)*L);
    end
end
fprintf('Exact variance ratio (AKF): %.1f s\n', toc);

%% Parallel pool
if num_workers < 0
    try
        [~, sysmem] = memory;
        available_gb = sysmem.PhysicalMemory.Available/2^30;
    catch
        available_gb = 8;
    end
    gb_per_worker = cfg.num_transmission_symbols*cfg.oversampling_factor*8*8/2^30;   % ~8 vectors of that length
    num_workers = max(1, min(feature('numcores'), floor(0.6*available_gb/gb_per_worker)));
    num_workers = min(num_workers, parcluster('Processes').NumWorkers);
end
if num_workers > 0
    pool = gcp('nocreate');
    if ~isempty(pool) && pool.NumWorkers ~= num_workers
        delete(pool);
        pool = [];
    end
    if isempty(pool)
        parpool('Processes', num_workers);
    end
end

%% Simulation: one Rx_phi per replication, shared by all cases
results = cell(M, 1);
tic;
parfor (r = 1:M, num_workers)
    results{r} = run_replication(cfg, cases, L_var_list, nL, seed_offset + r, t_grid);
end
fprintf('Simulation: %d replications in %.1f s (%d workers)\n', M, toc, max(num_workers, 1));

counts = zeros(M, NumGridPoints, nC, nL + 1);
nn = zeros(M, nC, nLv + 1);
s1 = zeros(M, nC, nLv + 1);
s2 = zeros(M, nC, nLv + 1);
for r = 1:M
    counts(r, :, :, :) = results{r}.counts;
    nn(r, :, :) = results{r}.n;
    s1(r, :, :) = results{r}.s1;
    s2(r, :, :) = results{r}.s2;
end
clear results;

ccdf_sim = nan(NumGridPoints, nC, nL + 1);
for c = 1:nC
    for j = 1:nL+1
        pooled = sum(counts(:, :, c, j), 1).'/sum(nn(:, c, j));
        reliable = sum(counts(:, :, c, j) > 0, 1).' >= min_hit_reps;
        ccdf_sim(reliable, c, j) = pooled(reliable);
    end
end

%% Moments of the simulation with bootstrap interval over the replications
rng(12345);
bw = zeros(num_bootstrap, M);
for b = 1:num_bootstrap
    bw(b, :) = histcounts(randi(M, 1, M), 0.5:1:M+0.5);
end
mean_sim = zeros(nC, nLv + 1, 3);           % estimate, lo, hi
var_sim = zeros(nC, nLv + 1, 3);
ratio_sim = zeros(nC, nLv + 1, 3);
for c = 1:nC
    n_c = squeeze(nn(:, c, :)); a1 = squeeze(s1(:, c, :)); a2 = squeeze(s2(:, c, :));   % M x (nLv+1)
    N_tot = sum(n_c, 1); S1 = sum(a1, 1); S2 = sum(a2, 1);
    mean_est = S1./N_tot;
    var_est = (S2 - S1.^2./N_tot)./(N_tot - 1);
    Nb = bw*n_c; S1b = bw*a1; S2b = bw*a2;
    mean_b = S1b./Nb;
    var_b = (S2b - S1b.^2./Nb)./(Nb - 1);
    ratio_b = var_b./var_b(:, 1);
    for j = 1:nLv+1
        mean_sim(c, j, :) = [mean_est(j), prctile(mean_b(:, j), [5 95])];
        var_sim(c, j, :) = [var_est(j), prctile(var_b(:, j), [5 95])];
        ratio_sim(c, j, :) = [var_est(j)/var_est(1), prctile(ratio_b(:, j), [5 95])];
    end
end

%% Theory CCDF (Monte Carlo of the generalized chi-square of the downsampled B)
ccdf_th = nan(NumGridPoints, nC, nL + 1);
mean_th_B = nan(nC, nLv + 1);
var_th_B = nan(nC, nLv + 1);
tic;
for c = 1:nC
    for j = 1:nL+1
        lam = mu_L{c, j}*sigma2_sym;
        mean_th_B(c, j) = sum(lam); var_th_B(c, j) = 2*sum(lam.^2);
        cnt = local_theory_counts_above(mu_L{c, j}, sigma2_sym, cfg.system_noise_power, numTheorySamples, t_grid(:, c), theoryChunkSize);
        ok = cnt >= 20;                     % at least 20 draws above: statistically resolved
        ccdf_th(ok, c, j) = cnt(ok)/numTheorySamples;
    end
end
fprintf('Theory CCDF (Monte Carlo): %.1f s\n', toc);

%% Numbers
L_all = [1, L_var_list];
for c = 1:nC
    fprintf('\n=== %s ===\n%9s %8s | %-23s | %-23s | %-17s\n', case_files{c}, 'L', 'L/N_CD', 'mean sim / theory(B)', 'var sim / theory(B)', 'ratio sim / exact');
    for j = 1:nLv+1
        L = L_all(j);
        k = find(L_dense == L, 1);
        fprintf('%9d %8.3f | %.4e / %.4e | %.4e / %.4e | %.4f / %.4f\n', L, L/N_CD, mean_sim(c, j, 1), mean_th_B(c, j), ...
            var_sim(c, j, 1), var_th_B(c, j), ratio_sim(c, j, 1), var_ratio_exact(k, c));
    end
end

%% Export
out_dir = fullfile(tempdir, 'blocklength_smoke');
if strcmp(profile_name, 'production')
    out_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Tex_Code', 'data', 'blocklength');
end
if save_results
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    col = @(prefix) strjoin(cellfun(@(t) [prefix t], tags, 'UniformOutput', false), ',');
    for c = 1:nC
        local_write_csv(fullfile(out_dir, [case_files{c} '_ccdf_simulation.csv']), ['Power,PowerNorm,' col('CCDF_')], ...
            [t_grid(:, c), t_grid(:, c)/mean_exact(c), squeeze(ccdf_sim(:, c, :))]);
        local_write_csv(fullfile(out_dir, [case_files{c} '_ccdf_theory.csv']), ['Power,PowerNorm,' col('CCDF_')], ...
            [t_grid(:, c), t_grid(:, c)/mean_exact(c), squeeze(ccdf_th(:, c, :))]);

        local_write_csv(fullfile(out_dir, [case_files{c} '_moments.csv']), ...
            'L,L_over_NCD,Mean,Mean_lo,Mean_hi,Var,Var_lo,Var_hi,VarRatio,VarRatio_lo,VarRatio_hi,MeanTheoryB,VarTheoryB', ...
            [L_all(:), L_all(:)/N_CD, squeeze(mean_sim(c, :, :)), squeeze(var_sim(c, :, :)), squeeze(ratio_sim(c, :, :)), ...
             mean_th_B(c, :).', var_th_B(c, :).']);
        local_write_csv(fullfile(out_dir, [case_files{c} '_variance_exact.csv']), 'L,L_over_NCD,VarRatio,Asymptote', ...
            [L_dense(:), L_dense(:)/N_CD, var_ratio_exact(:, c), asymptote(:, c)]);

        nmax = max(cellfun(@numel, mu_L(c, :)));
        spec = nan(nmax, nL + 1);
        for j = 1:nL+1
            m = sort(mu_L{c, j}, 'descend');
            spec(1:numel(m), j) = m;
        end
        local_write_csv(fullfile(out_dir, [case_files{c} '_spectrum.csv']), ['Index,' col('Mu_')], [(1:nmax).', spec]);
    end

    fid = fopen(fullfile(out_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'script = experiments/export_blocklength_for_paper.m\n');
    fprintf(fid, 'profile = %s\n', profile_name);
    fprintf(fid, 'date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'matlab_version = %s\n', version);
    fprintf(fid, 'system = %s\n', system_name);
    fprintf(fid, 'replications_M = %d\n', M);
    fprintf(fid, 'symbols_per_replication = %d\n', cfg.num_transmission_symbols);
    fprintf(fid, 'seeds = rng(%d + r), r = 1..%d\n', seed_offset, M);
    fprintf(fid, 'L_multipliers (CCDF, L/N_CD) = %s, extra for moments = %s\n', mat2str(L_multipliers), mat2str(L_extra_multipliers));
    fprintf(fid, 'L_list (CCDF, symbols) = %s, L_ds_list = %s, N_ds = %d, K_ds = %.6f\n', mat2str(L_list), mat2str(L_ds_list), N_ds, K_ds);
    fprintf(fid, 'L_var_list (moments, symbols) = %s\n', mat2str(L_var_list));
    fprintf(fid, 'column tags: %s (inst = L = 1, otherwise L/N_CD)\n', strjoin(tags, ', '));
    fprintf(fid, 'simulation = TGN model on direct LO phase paths (genie), block mean of the model power over L consecutive symbols, non-overlapping\n');
    fprintf(fid, 'ccdf_simulation rows are nan where fewer than %d replications contain an exceedance\n', min_hit_reps);
    fprintf(fid, 'PowerNorm = Power / exact theoretical mean power (calculate_theoretical_akf), per case: %s\n', mat2str(mean_exact, 6));
    fprintf(fid, 'theory ccdf = Monte Carlo (%g draws) of the generalized chi-square of the downsampled B, nan below 20 draws\n', numTheorySamples);
    fprintf(fid, 'moments band = 5th/95th percentile of %d bootstrap resamples of the replications (rng 12345)\n', num_bootstrap);
    fprintf(fid, 'variance_exact = exact AKF theory (calculate_theoretical_akf), V(L) = Var{block mean}/Var{instantaneous}; Asymptote = gamma_0/(C(0) L)\n');
    cfg_fields = fieldnames(cfg);
    for i = 1:numel(cfg_fields)
        value = cfg.(cfg_fields{i});
        if ischar(value)
            fprintf(fid, 'cfg.%s = %s\n', cfg_fields{i}, value);
        elseif isnumeric(value) && isscalar(value)
            fprintf(fid, 'cfg.%s = %.10g\n', cfg_fields{i}, value);
        end
    end
    fclose(fid);
    fprintf('\nExported to %s\n', out_dir);
else
    fprintf('save_results = false: nothing written to disk (set save_results = true at the top of the script to export).\n');
end

%% Quick look
colors = lines(nL + 1);
figure('Name', 'CCDF per case');
tiledlayout(1, nC, 'TileSpacing', 'compact');
for c = 1:nC
    nexttile; hold on;
    for j = 1:nL+1
        semilogy(t_grid(:, c), ccdf_sim(:, c, j), '-', 'Color', colors(j, :), 'LineWidth', 1.5);
        semilogy(t_grid(:, c), ccdf_th(:, c, j), '--', 'Color', colors(j, :), 'LineWidth', 1);
    end
    set(gca, 'YScale', 'log'); grid on; ylim([1e-4 1]); title(case_files{c});
    xlabel('Power'); ylabel('CCDF');
end
legend(tags, 'Location', 'southwest');
figure('Name', 'Variance ratio');
hold on;
for c = 1:nC
    loglog(L_dense/N_CD, var_ratio_exact(:, c), '-', 'Color', colors(c, :), 'LineWidth', 1.5);
    loglog(L_dense/N_CD, asymptote(:, c), '--', 'Color', colors(c, :));
    loglog(L_all/N_CD, squeeze(ratio_sim(c, :, 1)), 'o', 'Color', colors(c, :));
end
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on; xlabel('L/N_{CD}'); ylabel('Var ratio'); legend(case_files);

%% Local functions
function out = run_replication(cfg, cases, L_var_list, nL, seed, t_grid)
%RUN_REPLICATION One LO phase path -> model power of every case -> per case
%   moments for L = 1 and every block length of L_var_list, and counts above
%   the thresholds for L = 1 and the first nL block lengths (the CCDF ones).
    rng(seed);
    nC = numel(cases); nLv = numel(L_var_list); G = size(t_grid, 1);
    Rx_phi = cumsum(sqrt(cfg.sigma2_LO)*randn(cfg.num_transmission_symbols*cfg.oversampling_factor, 1)) + 2*pi*rand(1);
    out.counts = zeros(G, nC, nL + 1);
    out.n = zeros(nC, nLv + 1); out.s1 = zeros(nC, nLv + 1); out.s2 = zeros(nC, nLv + 1);
    for c = 1:nC
        switch cases{c}
            case 'LO'
                P = calculate_EEPN_distortion_power_LO_phase_cancellation(Rx_phi, cfg);
            case 'CPR'
                P = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
            case 'TR'
                P = calculate_EEPN_distortion_power_full_compensation(Rx_phi, cfg);
        end
        P = cfg.system_noise_power + P(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);
        for j = 1:nLv+1
            if j == 1
                x = P;
            else
                L = L_var_list(j-1);
                nB = floor(numel(P)/L);
                x = mean(reshape(P(1:nB*L), L, nB), 1).';
            end
            if j <= nL + 1
                out.counts(:, c, j) = local_counts_above(x, t_grid(:, c));
            end
            out.n(c, j) = numel(x); out.s1(c, j) = sum(x); out.s2(c, j) = sum(x.^2);
        end
    end
end

function mu = clean_eigs(mu)
%CLEAN_EIGS Drop numerically-zero/negative eigenvalues (rank-deficient A for
%   the polynomial-fit case) and return a column vector.
    mu = mu(:);
    mu = mu(mu > 1e-10*max(mu));
end

function A = build_A(kind, N)
%BUILD_A Gram matrix A = H'*H/(N+1) of the case (09_derivation.tex).
    D = triu(ones(N+1, N));
    switch kind
        case 'LO'      % app:derivation_LO, N even
            Mh = N/2;
            D_M = triu(ones(Mh));
            H = [D_M, zeros(Mh); zeros(1, N); zeros(Mh), -D_M.'];
        case 'CPR'     % app:derivation_CPR
            H = (eye(N+1) - ones(N+1)/(N+1)) * D;
        case 'TR'      % apdx:derivation_adaptive_filtering, order 1
            u = (0:N).'/N;
            V = u.^(0:1);
            H = (eye(N+1) - V*((V.'*V)\V.')) * D;
        otherwise
            error('Unknown case %s', kind);
    end
    A = (H.' * H)/(N + 1);
end

function B = build_B_block(A, N, L)
%BUILD_B_BLOCK B = (1/L)*sum_{r=0}^{L-1} S_r'*A*S_r (sec:statistics:block).
    B = zeros(N+L-1);
    for r = 0:L-1
        B(r+1:r+N, r+1:r+N) = B(r+1:r+N, r+1:r+N) + A;
    end
    B = B/L;
end

function counts_above = local_theory_counts_above(mu, sigma2, noise_power, numSamples, t_grid, chunkSize)
%LOCAL_THEORY_COUNTS_ABOVE Streamed Monte Carlo counts-above-threshold for
%   noise_power + sigma2*sum_q mu(q)*Y_q^2 (Y_q iid N(0,1)).
    counts_above = zeros(size(t_grid));
    remaining = numSamples;
    while remaining > 0
        n_chunk = min(chunkSize, remaining);
        samples = noise_power + sigma2*((randn(n_chunk, numel(mu)).^2)*mu(:));
        counts_above = counts_above + local_counts_above(samples, t_grid);
        remaining = remaining - n_chunk;
    end
end

function counts_above = local_counts_above(samples, t_grid)
%LOCAL_COUNTS_ABOVE Number of samples >= each (increasing) threshold in
%   t_grid, via histcounts over [-Inf, t_1, ..., t_G, Inf].
    edges = [-inf; t_grid(:); inf];
    bin_counts = histcounts(samples(:), edges);
    from_top = cumsum(bin_counts, 'reverse');
    counts_above = from_top(2:end).';
end

function local_write_csv(path, header, data)
%LOCAL_WRITE_CSV Comma-separated text file with a one-line header (nan stays "nan").
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', header);
    format = [repmat('%.10g,', 1, size(data, 2)-1), '%.10g\n'];
    fprintf(fid, format, data.');
    fclose(fid);
end
