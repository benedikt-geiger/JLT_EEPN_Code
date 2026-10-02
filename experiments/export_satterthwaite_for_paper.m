%EXPORT_SATTERTHWAITE_FOR_PAPER Scaled chi-square (Satterthwaite) approximation of the
%block-averaged EEPN distortion power and the equivalent AWGN block length (LO-PC, CPR,
%timing recovery), exported as CSV for the paper figures in Tex_Code/tikz/
%(blocklength_ccdf.tex: dotted curves, effective_blocklength.tex) and the numbers in
%Tex_Code/tex_files/07_simulation_results.tex, Sec. sec:statistics:satterthwaite.
%
%   Pure theory on top of export_blocklength_for_paper.m (no new simulation, about 30 s):
%     * exact moments from the exact AKF (calculate_theoretical_akf.m):
%         Beff(L) = mu^2/Var{block mean} = Beff(1)/V(L),  Beff(1) = mu^2/C(0),
%         for L >= N:  Beff(L) = mu^2 L^2/(gamma_0 L - gamma_1)  ->  mu^2 L/gamma_0;
%     * Satterthwaite: block mean/mu ~ chi2_{2 Beff}/(2 Beff), i.e. Gamma(shape Beff, scale 1/Beff),
%         CCDF(x) = gammainc(Beff*x, Beff, 'upper'), x = power/mu;
%     * quantile error of the approximation against the generalized chi-square of the
%       downsampled block matrix (same coarse grid as export_blocklength_for_paper.m),
%       evaluated with the Lugannani-Rice saddlepoint (calculate_theoretical_ccdf.m).
%       Both use the same eigenvalues (same mean and variance), so only the shape differs.
%
%   Block lengths: L in symbols (the paper's B), L_over_NCD = L/N_CD, N_CD = cfg.CD_memory + 1.
%
%   Reads (written by export_blocklength_for_paper.m, profile 'production'):
%     Tex_Code/data/blocklength/<case>_ccdf_theory.csv   threshold grid (Power, PowerNorm)
%     Tex_Code/data/blocklength/<case>_moments.csv       simulated mean and variance per L
%   Writes (only if save_results), to Tex_Code/data/blocklength/:
%     <case>_ccdf_satterthwaite.csv        Power,PowerNorm,CCDF_inst,CCDF_0.25,...,CCDF_8
%     <case>_effective_blocklength.csv     L,L_over_NCD,Beff,Beff_asymptote,Beff_AWGN (dense L grid)
%     <case>_effective_blocklength_sim.csv L,L_over_NCD,Beff,Beff_lo,Beff_hi (simulation)
%     satterthwaite_quantile_error.csv     relative quantile error per case, L and CCDF level
%     run_parameters_satterthwaite.txt

clear; close all;
addpath('..'); addpath('../configs');

% Write CSVs to Tex_Code/data/blocklength/? Default false: a plain run only computes and prints.
save_results = false;
if strcmp(getenv('EEPN_SATTERTHWAITE_SAVE'), '1')     % same switch for matlab -batch runs
    save_results = true;
end

%% System configuration and block lengths (identical to export_blocklength_for_paper.m)
system_name = 'Terrestrial';
cfg = system_config(system_name);
cfg.oversampling_factor = 2;
cfg.compensation_order = 1;                 % timing recovery = order-1 adaptive filtering
cfg.num_transmission_symbols = 1;
cfg = init_parameter(cfg);

cases = {'LO', 'CPR', 'TR'};
case_files = {'LOPC', 'CPR', 'TR'};
scheme_names = {'LO_phase_cancellation', 'CPR', 'full_compensation'};
L_multipliers = [0.25 0.5 1 2 4 8];         % CCDF block lengths in multiples of N_CD (coarse-grid rounded)
L_extra_multipliers = [16 32 64];           % additional block lengths for the quantile errors
N_ds = 52;                                  % coarse cfg.CD_memory (even), n_ds = N_ds + 1 phase samples
ccdf_levels = [1e-2 1e-3 1e-4 1e-6];

N = cfg.CD_memory;                          % number of phase increments (paper: N)
N_CD = N + 1;                               % number of phase samples (paper: N_CD)
n_ds = N_ds + 1;
K_ds = N_CD/n_ds;
L_ds_list = max(round(L_multipliers*n_ds), 1);
L_list = round(K_ds*L_ds_list);
L_ds_extra = round(L_extra_multipliers*n_ds);
L_extra = round(L_extra_multipliers*N_CD);
tags = [{'inst'}, arrayfun(@(x) sprintf('%g', x), L_multipliers, 'UniformOutput', false)];
data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Tex_Code', 'data', 'blocklength');
nC = numel(cases);

fprintf('N_CD = %d (cfg.CD_memory = %d), N_ds = %d, K_ds = %.4f\n', N_CD, N, N_ds, K_ds);
fprintf('L_list = %s\n', mat2str(L_list));

%% Exact moments: mean, C(0), V(L), gamma_0, gamma_1 from the exact AKF
L_dense = unique(round(logspace(0, log10(100*N), 90)));
L_dense = unique([L_dense, L_list, L_extra]);
Beff_dense = zeros(numel(L_dense), nC);
Beff_asym = zeros(numel(L_dense), nC);
mean_exact = zeros(1, nC);
Beff1 = zeros(1, nC);
gamma0 = zeros(1, nC);
gamma1 = zeros(1, nC);
tic;
for c = 1:nC
    [akf, mu_c] = calculate_theoretical_akf(0:N-1, cfg, scheme_names{c});
    C = akf - mu_c^2;                       % C(0..N-1); C = 0 for |lag| >= N
    mean_exact(c) = mu_c;
    Beff1(c) = mu_c^2/C(1);
    gamma0(c) = C(1) + 2*sum(C(2:end));
    gamma1(c) = 2*sum((1:N-1).*C(2:end));
    for k = 1:numel(L_dense)
        L = L_dense(k);
        i = 1:min(L-1, N-1);
        var_block = (L*C(1) + 2*sum((L - i).*C(i + 1)))/L^2;
        Beff_dense(k, c) = mu_c^2/var_block;
        Beff_asym(k, c) = mu_c^2*L/gamma0(c);
    end
end
fprintf('Exact moments (AKF): %.1f s\n', toc);

Beff_at = @(c, L) Beff_dense(L_dense == L, c);

fprintf('\n%-5s %10s %12s %14s %14s\n', 'case', 'Beff(1)', 'N_CD mu^2/g0', 'Beff(8 N_CD)', 'B/Beff (B>>N)');
for c = 1:nC
    fprintf('%-5s %10.4f %12.4f %14.3f %14.1f\n', case_files{c}, Beff1(c), N_CD*mean_exact(c)^2/gamma0(c), ...
        Beff_at(c, L_list(end)), gamma0(c)/mean_exact(c)^2);
end
fprintf('Closed forms: LO-PC 3/2(N^2-1)/(N^2+3) = %.4f, CPR 5/4(N^2-1)/(N^2+7/2) = %.4f, TR (P=1, large N) 28/11 = %.4f\n', ...
    1.5*(N_CD^2-1)/(N_CD^2+3), 1.25*(N_CD^2-1)/(N_CD^2+3.5), 28/11);

%% Universality check: Beff(1) and N_CD mu^2/gamma_0 for a smaller window (and order P = 10)
cfg_small = cfg;
cfg_small.CD_memory = 1000;
fprintf('\nUniversality (N_CD = %d):', cfg_small.CD_memory + 1);
for c = 1:nC
    [akf, mu_c] = calculate_theoretical_akf(0:cfg_small.CD_memory-1, cfg_small, scheme_names{c});
    C = akf - mu_c^2;
    fprintf('  %s: Beff(1) = %.4f, N_CD mu^2/g0 = %.4f;', case_files{c}, mu_c^2/C(1), ...
        (cfg_small.CD_memory + 1)*mu_c^2/(C(1) + 2*sum(C(2:end))));
end
cfg_small.compensation_order = 10;
[akf, mu_c] = calculate_theoretical_akf(0:cfg_small.CD_memory-1, cfg_small, 'full_compensation');
C = akf - mu_c^2;
fprintf('\n  AF P=10: Beff(1) = %.4f (large N: 3025/254 = %.4f), N_CD mu^2/g0 = %.4f\n', mu_c^2/C(1), 3025/254, ...
    (cfg_small.CD_memory + 1)*mu_c^2/(C(1) + 2*sum(C(2:end))));

%% Satterthwaite CCDF on the threshold grid of the existing theory CSVs
L_ccdf = [1, L_list];
ccdf_satt = cell(1, nC);
grid_power = cell(1, nC);
grid_norm = cell(1, nC);
for c = 1:nC
    T = readmatrix(fullfile(data_dir, [case_files{c} '_ccdf_theory.csv']), 'NumHeaderLines', 1);
    grid_power{c} = T(:, 1);
    grid_norm{c} = T(:, 2);                 % Power / exact mean
    th = T(:, 3:end);
    S = zeros(numel(grid_norm{c}), numel(L_ccdf));
    for j = 1:numel(L_ccdf)
        b = Beff_at(c, L_ccdf(j));
        S(:, j) = gammainc(b*grid_norm{c}, b, 'upper');
    end
    S(S < 1e-12) = nan;                     % below the plotted range; avoids log(0) in pgfplots
    ccdf_satt{c} = S;
    % Bulk check against the Monte Carlo theory CSV (generalized chi-square)
    ok = th > 1e-2 & th < 0.9;
    fprintf('%s: max |log10 CCDF_satt - log10 CCDF_theory| in the bulk (1e-2..0.9): %s\n', case_files{c}, ...
        mat2str(max(abs(log10(S) - log10(th)).*ok, [], 1), 3));
end

%% Coarse-grid eigenvalues: Beff from the spectrum and quantile errors of the approximation
L_q = [1, L_list, L_extra];
L_ds_q = [1, L_ds_list, L_ds_extra];
nq = numel(L_q);
qerr = nan(nC, nq, numel(ccdf_levels));
Beff_eig = nan(nC, nq);
tail_ratio = nan(nC, nq);
tic;
for c = 1:nC
    A_ds = build_A(cases{c}, N_ds);
    for j = 1:nq
        lam = clean_eigs(K_ds*eig(build_B_block(A_ds, N_ds, L_ds_q(j))));   % unscaled eigenvalues (without sigma_ph^2)
        Beff_eig(c, j) = sum(lam)^2/(2*sum(lam.^2));
        tail_ratio(c, j) = max(lam)*sum(lam)/sum(lam.^2);
        sigma2 = 2*pi*cfg.linewidth/cfg.symbol_rate;
        m = sigma2*sum(lam); s = sqrt(2*sigma2^2*sum(lam.^2));
        for p = 1:numel(ccdf_levels)
            q_gx2 = gx2_quantile(ccdf_levels(p), lam, cfg, m, s);
            q_satt = m*gammaincinv(ccdf_levels(p), Beff_eig(c, j), 'upper')/Beff_eig(c, j);
            qerr(c, j, p) = q_satt/q_gx2 - 1;
        end
    end
end
fprintf('Coarse spectra and quantiles: %.1f s\n', toc);

for c = 1:nC
    fprintf('\n=== %s: Satterthwaite quantile error (%%) vs. generalized chi-square (coarse grid) ===\n', case_files{c});
    fprintf('%8s %8s %9s %9s %8s |', 'L', 'L/N_CD', 'Beff', 'Beff_eig', 'tailrat');
    fprintf(' %8.0e', ccdf_levels); fprintf('\n');
    for j = 1:nq
        fprintf('%8d %8.3f %9.3f %9.3f %8.3f |', L_q(j), L_q(j)/N_CD, Beff_at(c, L_q(j)), Beff_eig(c, j), tail_ratio(c, j));
        fprintf(' %8.1f', 100*squeeze(qerr(c, j, :))); fprintf('\n');
    end
end

%% Simulated Beff = Mean^2/Var (interval from the bootstrap band of the variance at fixed mean)
Beff_sim = cell(1, nC);
for c = 1:nC
    Mo = readmatrix(fullfile(data_dir, [case_files{c} '_moments.csv']), 'NumHeaderLines', 1);
    % columns: L,L_over_NCD,Mean,Mean_lo,Mean_hi,Var,Var_lo,Var_hi,...
    Beff_sim{c} = [Mo(:, 1), Mo(:, 2), Mo(:, 3).^2./Mo(:, 6), Mo(:, 3).^2./Mo(:, 8), Mo(:, 3).^2./Mo(:, 7)];
    fprintf('%s simulated Beff / exact: %s\n', case_files{c}, ...
        mat2str(Beff_sim{c}(:, 3).'./arrayfun(@(L) Beff_at(c, L), Mo(:, 1).'), 4));
end

%% Export
if save_results
    col = @(prefix) strjoin(cellfun(@(t) [prefix t], tags, 'UniformOutput', false), ',');
    for c = 1:nC
        local_write_csv(fullfile(data_dir, [case_files{c} '_ccdf_satterthwaite.csv']), ['Power,PowerNorm,' col('CCDF_')], ...
            [grid_power{c}, grid_norm{c}, ccdf_satt{c}]);
        local_write_csv(fullfile(data_dir, [case_files{c} '_effective_blocklength.csv']), ...
            'L,L_over_NCD,Beff,Beff_asymptote,Beff_AWGN', ...
            [L_dense(:), L_dense(:)/N_CD, Beff_dense(:, c), Beff_asym(:, c), L_dense(:)]);
        local_write_csv(fullfile(data_dir, [case_files{c} '_effective_blocklength_sim.csv']), ...
            'L,L_over_NCD,Beff,Beff_lo,Beff_hi', Beff_sim{c});
    end
    rows = [];
    for c = 1:nC
        for j = 1:nq
            rows = [rows; c, L_q(j), L_q(j)/N_CD, Beff_at(c, L_q(j)), Beff_eig(c, j), tail_ratio(c, j), squeeze(qerr(c, j, :)).']; %#ok<AGROW>
        end
    end
    local_write_csv(fullfile(data_dir, 'satterthwaite_quantile_error.csv'), ...
        ['Case,L,L_over_NCD,Beff,Beff_eig,TailRatio,' strjoin(arrayfun(@(p) sprintf('RelErr_%g', p), ccdf_levels, 'UniformOutput', false), ',')], rows);

    fid = fopen(fullfile(data_dir, 'run_parameters_satterthwaite.txt'), 'w');
    fprintf(fid, 'script = experiments/export_satterthwaite_for_paper.m\n');
    fprintf(fid, 'date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'matlab_version = %s\n', version);
    fprintf(fid, 'system = %s, N_CD = %d (cfg.CD_memory = %d), N_ds = %d, K_ds = %.6f\n', system_name, N_CD, N, N_ds, K_ds);
    fprintf(fid, 'L_list (CCDF) = %s, L_extra (quantile errors) = %s\n', mat2str(L_list), mat2str(L_extra));
    fprintf(fid, 'Beff = mu^2/Var{block mean} from the exact AKF (calculate_theoretical_akf); Beff_asymptote = mu^2 L/gamma_0; Beff_AWGN = L\n');
    fprintf(fid, 'Beff(1) = %s, N_CD mu^2/gamma_0 = %s, gamma_0/mu^2 = %s (LOPC, CPR, TR)\n', mat2str(Beff1, 6), ...
        mat2str(N_CD*mean_exact.^2./gamma0, 6), mat2str(gamma0./mean_exact.^2, 6));
    fprintf(fid, 'ccdf_satterthwaite = gammainc(Beff*PowerNorm, Beff, ''upper''), exact mean and variance; nan below 1e-12; grid from <case>_ccdf_theory.csv\n');
    fprintf(fid, 'effective_blocklength_sim: Beff = Mean^2/Var of <case>_moments.csv; Beff_lo/hi = Mean^2/Var_hi and Mean^2/Var_lo (variance bootstrap band at fixed mean)\n');
    fprintf(fid, 'quantile_error: Case 1/2/3 = LOPC/CPR/TR; RelErr = q_Satterthwaite/q_gx2 - 1 at the given CCDF level; both from the same coarse-grid eigenvalues of the block matrix (K_ds-scaled), gx2 via Lugannani-Rice saddlepoint; TailRatio = lambda_1 sum(lambda)/sum(lambda^2)\n');
    fclose(fid);
    fprintf('\nExported to %s\n', data_dir);
else
    fprintf('\nsave_results = false: nothing written to disk (set EEPN_SATTERTHWAITE_SAVE=1 or save_results = true to export).\n');
end

%% Local functions
function q = gx2_quantile(p, lam, cfg, m, s)
%GX2_QUANTILE Power value with CCDF p of the generalized chi-square sigma2*sum(lam*chi2_1)
%   (saddlepoint, calculate_theoretical_ccdf.m); m, s: its mean and standard deviation.
    f = @(x) log(calculate_theoretical_ccdf(x, lam, cfg)) - log(p);
    lo = m + 0.5*s;                         % away from the mean (Lugannani-Rice is 0/0 there)
    hi = m + 4*s;
    while f(hi) > 0
        hi = m + 2*(hi - m);
    end
    q = fzero(f, [lo, hi]);
end

function mu = clean_eigs(mu)
%CLEAN_EIGS Drop numerically-zero/negative eigenvalues and return a column vector.
    mu = mu(:);
    mu = mu(mu > 1e-10*max(mu));
end

function A = build_A(kind, N)
%BUILD_A Gram matrix A = H'*H/(N+1) on a window with N increments (as in export_blocklength_for_paper.m).
    D = triu(ones(N+1, N));
    switch kind
        case 'LO'
            Mh = N/2;
            D_M = triu(ones(Mh));
            H = [D_M, zeros(Mh); zeros(1, N); zeros(Mh), -D_M.'];
        case 'CPR'
            H = (eye(N+1) - ones(N+1)/(N+1)) * D;
        case 'TR'
            u = (0:N).'/N;
            V = u.^(0:1);
            H = (eye(N+1) - V*((V.'*V)\V.')) * D;
        otherwise
            error('Unknown case %s', kind);
    end
    A = (H.' * H)/(N + 1);
end

function B = build_B_block(A, N, L)
%BUILD_B_BLOCK Block matrix (1/L)*sum_{r=0}^{L-1} S_r'*A*S_r (sec:statistics:block).
    B = zeros(N+L-1);
    for r = 0:L-1
        B(r+1:r+N, r+1:r+N) = B(r+1:r+N, r+1:r+N) + A;
    end
    B = B/L;
end

function local_write_csv(path, header, data)
%LOCAL_WRITE_CSV Comma-separated text file with a one-line header (nan stays "nan").
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', header);
    format = [repmat('%.10g,', 1, size(data, 2)-1), '%.10g\n'];
    fprintf(fid, format, data.');
    fclose(fid);
end
