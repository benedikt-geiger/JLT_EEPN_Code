%COMPARE_BLOCKLENGTH_TGN_CASES Blocklength impact on the EEPN distortion
%power for LO phase cancellation (LO-PC), CPR and timing recovery (order-1
%adaptive filtering), simulation (TGN model) vs. downsampled A/H-matrix
%theory.
%
%   Generalizes compare_blocklength_TGN.m (CPR only) to the other
%   compensation cases of Tex_Code/tex_files/09_derivation.tex. Per case:
%
%     Simulation: direct Rx_phi (Wiener phase at symbol rate) fed into the
%       case's calculate_EEPN_distortion_power_* function, block-averaged
%       over L consecutive symbols (non-overlapping blocks), M independent
%       replications pooled. LO-PC/CPR use calculate_EEPN_distortion_power_
%       LO_phase_cancellation/_CPR; timing recovery uses calculate_EEPN_
%       distortion_power_full_compensation with compensation_order=1 (the
%       FFT/normalized-offset engine windowed_polynomial_fit.m; the
%       cumsum-based windowed_linear_fit.m used by ..._timing_recovery.m
%       loses precision for millions of symbols because of its i^2 sums).
%
%     Theory: B = (1/L_ds) * sum_r S_r'*A_ds*S_r (sec:statistics:block)
%       with A_ds = H_ds'*H_ds/(N_ds+1) built explicitly from the case's H
%       matrix at the *downsampled* size, eigenvalues rescaled by K_ds
%       (sec:statistics:downsampled), then the generalized chi-square is
%       sampled by Monte Carlo (no saddlepoint), as in compare_blocklength_
%       TGN.m.
%
%   Downsampling alignment: N_CD+1 = K_ds*(N_ds+1) with real-valued K_ds
%   (see compare_blocklength_TGN.m: aligning on N_CD = K*N_ds leaves an
%   O(1/N_ds) scale bias). The block lengths are chosen on the coarse grid,
%   L_ds = round(m*n_ds), and the simulation uses L = round(K_ds*L_ds), so
%   theory and simulation share the same block length up to <0.5 sample.
%   N_ds must be even for LO-PC (H_LO needs M=N/2), hence n_ds is odd.
%
%   Numbers reported per case and L: empirical vs. theory mean/variance,
%   and the maximum |log10| gap between the empirical and theory CCDF where
%   both lie in [max(gap_ccdf_min, 30/n_eff), 1), n_eff = independent-window
%   count (samples*L/max(L,CD_memory)), i.e. only statistically supported CCDF.

clear; close all;
addpath('..');

%% Parameters (same system as compare_blocklength_TGN.m)
cfg.symbol_rate = 130e9;                    % Symbol rate in Baud
cfg.linewidth = 115e3;                      % LO linewidth in Hz
cfg.fiber_length = 2850;                    % Fiber length in km
cfg.oversampling_factor = 2;                % Oversampling factor
cfg.snr = 1300;                             % SNR in dB (effectively noise-free; isolates EEPN)
cfg.D_cd = 23e-12/(1e-9);                   % Chromatic dispersion parameter in s/(km*m)
cfg.compensation_order = 1;                 % Timing recovery = order-1 adaptive filtering

cases = {'LO', 'CPR', 'TR'};                       % subset of {'LO', 'CPR', 'TR'}

L_multipliers = [0.25 0.5 1 2 4 8];         % Block length in multiples of CD_memory (coarse-grid rounded)
blocksForLargestL = 100;                    % Blocks per replication for the largest L
M = 32;                                     % Independent replications pooled
seed_offset = 0;

N_ds = 52;                                  % Coarse N_CD (even); n_ds = N_ds+1
numTheorySamples = 4e5;                     % Monte Carlo draws of the generalized chi-square
theoryChunkSize = 2e4;
NumGridPoints = 200;
target_ccdf_depth = 1e-9;
gap_ccdf_min = 1e-3;

cfg.num_transmission_symbols = 1;
cfg = init_parameter(cfg);
assert(mod(N_ds, 2) == 0, 'N_ds must be even (LO-PC).');

%% Coarse grid and block lengths (shared by theory and simulation)
n_ds = N_ds + 1;
K_ds = (cfg.CD_memory + 1)/n_ds;
L_ds_list = max(round(L_multipliers*n_ds), 1);
L_list = round(K_ds*L_ds_list);
sigma2_sym = 2*pi*cfg.linewidth/cfg.symbol_rate;

cfg.num_transmission_symbols = max(L_list)*blocksForLargestL;
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;

fprintf('CD_memory = %d, N_ds = %d, K_ds = %.3f\n', cfg.CD_memory, N_ds, K_ds);
fprintf('L_ds_list = %s -> L_list = %s\n', mat2str(L_ds_list), mat2str(L_list));
fprintf('M = %d replications of %d symbols\n', M, cfg.num_transmission_symbols);

nC = numel(cases);
nL = numel(L_list);

%% Theory: eigenvalues of the downsampled B, per case and L
mu_L1 = cell(1, nC);
mu_L = cell(nC, nL);
t_grid = cell(1, nC);
for c = 1:nC
    A_ds = build_A(cases{c}, N_ds);
    mu_L1{c} = clean_eigs(K_ds*eig(build_B_block(A_ds, N_ds, 1)));
    for i = 1:nL
        mu_L{c, i} = clean_eigs(K_ds*eig(build_B_block(A_ds, N_ds, L_ds_list(i))));
    end

    % Regression check of the alignment against the exact full-size theory
    lam_ds = mu_L1{c}*sigma2_sym;
    switch cases{c}
        case 'LO'
            lam_ref = calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg);
        case 'CPR'
            lam_ref = calculate_theoretical_eigenvalues_CPR(cfg);
        case 'TR'
            lam_ref = calculate_theoretical_eigenvalues_compensation(cfg, 1);
    end
    [mean_ref, var_ref] = calculate_theoretical_moments(lam_ref, cfg);
    r_mean = sum(lam_ds)/mean_ref; r_var = 2*sum(lam_ds.^2)/var_ref;
    fprintf('[%s] L=1 downsampled/full theory: mean %.5f, variance %.5f%s\n', cases{c}, r_mean, r_var, ...
        ternary(strcmp(cases{c}, 'TR'), ' (full = asymptotic formula, approximate)', ''));
    if ~strcmp(cases{c}, 'TR')
        assert(abs(r_mean-1) < 5e-3 && abs(r_var-1) < 5e-3, ...
            '[%s] downsampled L=1 mean/variance deviate >0.5%% from exact theory.', cases{c});
    end

    mean_th = sum(lam_ds); var_th = 2*sum(lam_ds.^2);
    t_min = mean_th*1e-4;
    t_max = mean_th + 10*sqrt(var_th);
    while calculate_theoretical_ccdf(t_max, mu_L1{c}.', cfg) > target_ccdf_depth
        t_max = t_max*2;
    end
    t_grid{c} = logspace(log10(t_min), log10(t_max), NumGridPoints).';
end

%% Simulation: one Rx_phi per replication, shared by all cases
counts1 = cell(1, nC); n1 = zeros(1, nC); s1 = zeros(1, nC); s2 = zeros(1, nC);
pooled = cell(nC, nL);
for c = 1:nC
    counts1{c} = zeros(NumGridPoints, 1);
    for i = 1:nL, pooled{c, i} = []; end
end

tic;
for r = 1:M
    rng(seed_offset + r);
    Rx_phi = cumsum(sqrt(cfg.sigma2_LO)*randn(cfg.num_transmission_symbols*cfg.oversampling_factor, 1)) + 2*pi*rand(1);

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
        n_r = numel(P);

        counts1{c} = counts1{c} + local_counts_above(P, t_grid{c});
        n1(c) = n1(c) + n_r; s1(c) = s1(c) + sum(P); s2(c) = s2(c) + sum(P.^2);

        for i = 1:nL
            L = L_list(i);
            nB = floor(n_r/L);
            pooled{c, i} = [pooled{c, i}; mean(reshape(P(1:nB*L), L, nB), 1).']; %#ok<AGROW>
        end
    end
    fprintf('Replication %d/%d done (elapsed %.1f s, ETA %.1f s).\n', r, M, toc, toc/r*(M-r));
end

%% Figures and comparison table
for c = 1:nC
    figure(); hold on;
    labels = {};
    colors = lines(nL+1);
    tg = t_grid{c};

    emp = counts1{c}/n1(c);
    semilogy(tg, emp, '-', 'Color', colors(1, :), 'LineWidth', 2);
    th = local_theory_counts_above(mu_L1{c}, sigma2_sym, cfg.system_noise_power, numTheorySamples, tg, theoryChunkSize)/numTheorySamples;
    semilogy(tg, th, '--', 'Color', colors(1, :), 'LineWidth', 1.5);
    labels(end+1:end+2) = {sprintf('Sim L=1 (N=%d)', n1(c)), 'Theory L=1'};
    gap = ccdf_gap(emp, th, max(gap_ccdf_min, 30/(n1(c)/cfg.CD_memory)));
    lam = mu_L1{c}*sigma2_sym;
    fprintf('\n=== %s ===\n%8s %8s | %-23s | %-23s | %s\n', cases{c}, 'L', 'blocks', 'mean emp / theory', 'var emp / theory', 'max|log10 CCDF gap|');
    fprintf('%8d %8d | %.4e / %.4e | %.4e / %.4e | %.3f\n', 1, n1(c), s1(c)/n1(c), sum(lam), ...
        (s2(c)-s1(c)^2/n1(c))/(n1(c)-1), 2*sum(lam.^2), gap);

    for i = 1:nL
        x = pooled{c, i};
        emp = local_counts_above(x, tg)/numel(x);
        th = local_theory_counts_above(mu_L{c, i}, sigma2_sym, cfg.system_noise_power, numTheorySamples, tg, theoryChunkSize)/numTheorySamples;
        semilogy(tg, emp, '-', 'Color', colors(i+1, :), 'LineWidth', 2);
        semilogy(tg, th, '--', 'Color', colors(i+1, :), 'LineWidth', 1.5);
        labels(end+1:end+2) = {sprintf('Sim L=%d (%.2gxCD, N=%d)', L_list(i), L_list(i)/cfg.CD_memory, numel(x)), ...
            sprintf('Theory L_{ds}=%d', L_ds_list(i))}; %#ok<AGROW>
        lam = mu_L{c, i}*sigma2_sym;
        fprintf('%8d %8d | %.4e / %.4e | %.4e / %.4e | %.3f\n', L_list(i), numel(x), mean(x), sum(lam), ...
            var(x), 2*sum(lam.^2), ccdf_gap(emp, th, max(gap_ccdf_min, 30/(numel(x)*L_list(i)/max(L_list(i), cfg.CD_memory)))));
    end
    set(gca, 'YScale', 'log'); ylim([1e-3 1]); grid on;
    xlabel('Total power (EEPN + noise)'); ylabel('CCDF');
    legend(labels, 'Interpreter', 'none');
    title(sprintf('%s: blocklength impact, sim vs. downsampled theory (CD\\_memory=%d, N\\_ds=%d, M=%d)', ...
        cases{c}, cfg.CD_memory, N_ds, M));

    figure(); hold on;
    semilogy(sort(mu_L1{c}, 'descend'), 'LineWidth', 1.5);
    el = {'L=1'};
    for i = 1:nL
        semilogy(sort(mu_L{c, i}, 'descend'), 'LineWidth', 1.5);
        el{end+1} = sprintf('L_{ds}=%d', L_ds_list(i)); %#ok<AGROW>
    end
    set(gca, 'YScale', 'log'); grid on; legend(el);
    xlabel('Mode index q'); ylabel('\mu_q (K_{ds} \times downsampled)');
    title(sprintf('%s: eigenvalue spectra of B per blocklength', cases{c}));
end

%% Local functions
function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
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

function g = ccdf_gap(emp, th, ccdf_min)
%CCDF_GAP Max |log10(emp/th)| over grid points where both CCDFs lie in [ccdf_min, 1).
    ok = emp >= ccdf_min & th >= ccdf_min & emp < 1 & th < 1;
    if any(ok), g = max(abs(log10(emp(ok)./th(ok)))); else, g = NaN; end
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
%LOCAL_COUNTS_ABOVE Number of samples strictly greater than each threshold
%   (single sort + step interpolation; see compare_blocklength_TGN.m).
    s = sort(samples(:));
    n = numel(s);
    [s_unique, ia] = unique(s, 'last');
    counts_le = interp1(s_unique, ia, t_grid, 'previous', 'extrap');
    counts_le(t_grid < s_unique(1)) = 0;
    counts_le(t_grid >= s_unique(end)) = n;
    counts_above = n - counts_le;
end
