%COMPARE_MOMENTS_VS_ORDER Simulated vs. theoretical mean and variance of
%the instantaneous EEPN distortion power for LO phase cancellation (LO-PC,
%"order -1"), CPR (m = 0) and order-m polynomial compensation (model level).
%
%   Same simulation set-up as compare_AKF_schemes.m ("Level 1" of
%   compare_CPR_AKF.m): for every replication one LO phase path is
%   generated directly (same two lines as generate_received_symbols.m; no
%   Tx/channel/Rx chain) and fed to
%     calculate_EEPN_distortion_power_LO_phase_cancellation.m (LO-PC),
%     calculate_EEPN_distortion_power_CPR.m                   (CPR, m = 0),
%     calculate_EEPN_distortion_power_full_compensation.m     (order m).
%   All schemes share the same phase paths within a replication; the
%   uncertainty comes from independent replications only (95 % t-interval,
%   Code/README.md). Per replication only the sample mean and the centered
%   sample variance of the (edge-trimmed) power sequence are kept.
%
%   Theory: calculate_theoretical_moments_exact.m (exact discrete model,
%   mean = sigma^2 tr(A), variance = 2 sigma^4 tr(A^2)); see
%   Tex_Code/tex_files/06_statistial_analysis.tex and
%   99_apdx_eigenvalues.tex. Results are reported in absolute units and
%   normalized to sigma^2 N' (mean) and (sigma^2 N')^2 (variance),
%   N' = N_CD + 1, which makes them independent of linewidth/symbol rate.
%
%   Estimator note: the per-run centered variance is biased low by the
%   variance of the run's sample mean, relative about -a/eta with eta =
%   T/N' and a ~ 0.6-0.7 (block_variance_derivations.tex), i.e. ~0.6 % for
%   T = 1e6 and ~0.13 % for T = 5e6 -- below the confidence intervals.
%
%   Output: .mat in Code/results/ and CSV files with a one-line header
%   (Order = -1 for LO-PC, 0 for CPR, m otherwise; Mean in units of
%   sigma^2 N', Var in units of (sigma^2 N')^2). The CSVs go to
%   Tex_Code/data/moments_vs_order/ for run_mode = 'long' and to the system
%   temp folder otherwise. Plots: plot_moments_vs_order.m.

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk (.mat in Code/results/, CSV in Tex_Code/data/)? Default false: a plain run
% only computes, prints and plots. Set to true deliberately for a (re-)export.
save_results = false;

%% Run mode and plan
% 'smoke' ~1.5 min, 'long' ~40+ min (ask before running, see memory:
% MATLAB run duration). Cost per replication at T = 2e6: ~0.5 s for
% LO-PC/CPR, 1.7 s (m = 1) ... 8 s (m = 10); roughly linear in T.
run_mode = 'smoke';                          % 'smoke' | 'long'

switch run_mode
    case 'smoke'
        plan.M = 6;    plan.T = 1e6;         % replications, symbols per replication
        plan.orders = [0:6, 8, 10];          % polynomial orders m (0 = CPR)
        plan.seed_offset = 400000;
    case 'long'
        plan.M = 100;  plan.T = 5e6;
        plan.orders = 0:10;
        plan.seed_offset = 500000;
    otherwise
        error('Unknown run_mode "%s".', run_mode);
end

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (the model does not use it; kept for init_parameter)

%% Parameters (same as compare_AKF_schemes.m)
cfg.oversampling_factor = 2;                % Oversampling factor
cfg.num_transmission_symbols = plan.T;      % Symbols per replication

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;
N = cfg.CD_memory;
sigma2 = 2*pi*cfg.linewidth/cfg.symbol_rate;
norm_mean = sigma2*(N + 1);                 % sigma^2 N'
norm_var = norm_mean^2;

% label, model function, theory scheme, order (LO-PC: -1)
orders = [-1, plan.orders];
S = numel(orders);
schemes = cell(S, 4);
for s = 1:S
    m = orders(s);
    if m < 0
        schemes(s, :) = {'LO-PC', @calculate_EEPN_distortion_power_LO_phase_cancellation, 'LO_phase_cancellation', -1};
    elseif m == 0
        schemes(s, :) = {'CPR (m = 0)', @calculate_EEPN_distortion_power_CPR, 'CPR', 0};
    else
        schemes(s, :) = {sprintf('m = %d', m), @calculate_EEPN_distortion_power_full_compensation, 'full_compensation', m};
    end
end
cfg_s = cell(S, 1);
for s = 1:S
    cfg_s{s} = cfg;
    if schemes{s, 4} >= 0
        cfg_s{s}.compensation_order = schemes{s, 4};
    end
end

fprintf('run_mode = %s: N_CD = %d, M = %d replications x %d symbols, %d schemes\n', ...
    run_mode, N, plan.M, plan.T, S);
fprintf('sigma^2 = %.4e rad^2, sigma^2 N'' = %.5f rad^2\n', sigma2, norm_mean);

%% Theory (exact discrete) and closed-form cross-check
mu_th = zeros(S, 1);
var_th = zeros(S, 1);
for s = 1:S
    [mu_th(s), var_th(s)] = calculate_theoretical_moments_exact(cfg_s{s}, schemes{s, 3}, 'exact');
    [mu_cf, var_cf] = calculate_theoretical_moments_exact(cfg_s{s}, schemes{s, 3}, 'closed_form');
    % closed forms are exact for LO-PC/CPR, O(1/N'^2) continuum approximation for m >= 1
    tol = 1e-8 + (schemes{s, 4} >= 1)*2e-5;
    assert(abs(mu_th(s)/mu_cf - 1) < tol && abs(var_th(s)/var_cf - 1) < tol, ...
        'Exact theory and closed form disagree for %s.', schemes{s, 1});
end
cv_th = sqrt(var_th)./mu_th;

%% Simulation: shared LO phase paths, all schemes per replication
M = plan.M;
discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);
means = zeros(M, S);
vars = zeros(M, S);
t_scheme = zeros(1, S);

tic;
for r = 1:M
    rng(plan.seed_offset + r);
    Rx_delta_phi = sqrt(cfg.sigma2_LO)*randn(plan.T*cfg.oversampling_factor, 1);
    Rx_phi = cumsum(Rx_delta_phi) + 2*pi*rand(1);
    for s = 1:S
        t0 = tic;
        x = discard(schemes{s, 2}(Rx_phi, cfg_s{s}));
        means(r, s) = mean(x);
        vars(r, s) = var(x, 1);              % centered, 1/n
        t_scheme(s) = t_scheme(s) + toc(t0);
    end
    fprintf('  replication %d/%d done (%.0f s elapsed)\n', r, M, toc);
end
elapsed = toc;
fprintf('Simulation: %.1f s total (%.1f s/replication); per scheme [s]: %s\n', ...
    elapsed, elapsed/M, sprintf('%.1f ', t_scheme));

%% Aggregation over replications
tq = tinv(0.975, M-1);
cvs = sqrt(vars)./means;
agg = struct();
for name = {'mean', 'var', 'cv'}
    switch name{1}
        case 'mean', d = means;
        case 'var',  d = vars;
        case 'cv',   d = cvs;
    end
    agg.(name{1}).est = mean(d, 1).';
    agg.(name{1}).se = std(d, 0, 1).'/sqrt(M);
    agg.(name{1}).ci = tq*agg.(name{1}).se;
end

%% Numbers: simulation vs. theory
fprintf('\nNormalized: mean in units of sigma^2 N'', variance in units of (sigma^2 N'')^2\n');
fprintf('%-12s %5s | %9s %9s %8s %6s | %10s %10s %8s %6s | %6s %6s\n', 'scheme', 'order', ...
    'mean_th', 'mean_sim', 'dev', 'z', 'var_th', 'var_sim', 'dev', 'z', 'CV_th', 'CV_sim');
for s = 1:S
    z_mu = (agg.mean.est(s) - mu_th(s))/agg.mean.se(s);
    z_v = (agg.var.est(s) - var_th(s))/agg.var.se(s);
    fprintf('%-12s %5d | %9.5f %9.5f %+7.2f%% %6.2f | %10.4e %10.4e %+7.2f%% %6.2f | %6.4f %6.4f\n', ...
        schemes{s, 1}, orders(s), mu_th(s)/norm_mean, agg.mean.est(s)/norm_mean, ...
        100*(agg.mean.est(s)/mu_th(s) - 1), z_mu, var_th(s)/norm_var, agg.var.est(s)/norm_var, ...
        100*(agg.var.est(s)/var_th(s) - 1), z_v, cv_th(s), agg.cv.est(s));
end
fprintf(['(dev = relative deviation of the replication mean from the exact theory; z = deviation/SE,\n' ...
    ' SE from %d independent replications. Relative 95%% CI half-width: mean %s %%, variance %s %%.)\n'], ...
    M, mat2str(round(100*max(agg.mean.ci./agg.mean.est), 2)), ...
    mat2str(round(100*max(agg.var.ci./agg.var.est), 1)));
fprintf('\nAbsolute theory: mean [rad^2], variance [rad^4]\n');
for s = 1:S
    fprintf('%-12s  mean %.4e   var %.4e\n', schemes{s, 1}, mu_th(s), var_th(s));
end

%% Save results
if save_results
    script_dir = fileparts(mfilename('fullpath'));
    results_dir = fullfile(script_dir, '..', 'results');
    if ~exist(results_dir, 'dir')
        mkdir(results_dir);
    end
    results = struct('run_mode', run_mode, 'plan', plan, 'cfg', cfg, 'matlab_version', version(), ...
        'labels', {schemes(:, 1)}, 'theory_schemes', {schemes(:, 3)}, 'orders', orders, ...
        'norm_mean', norm_mean, 'norm_var', norm_var, 'mu_theory', mu_th, 'var_theory', var_th, ...
        'means', means, 'vars', vars, 'agg', agg);
    results_file = fullfile(results_dir, sprintf('compare_moments_vs_order_%s_%s_%s.mat', run_mode, system_name, ...
        char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
    save(results_file, 'results');
    fprintf('Saved %s\n', results_file);

    %% CSV export (header + comma-separated, one file per kind)
    if strcmp(run_mode, 'long')
        out_dir = fullfile(script_dir, '..', '..', 'Tex_Code', 'data', 'moments_vs_order');
    else
        out_dir = fullfile(tempdir, 'moments_vs_order_smoke');
    end
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    local_write_csv(fullfile(out_dir, 'moments_vs_order_simulation.csv'), ...
        'Order,Mean,Mean_lo,Mean_hi,Var,Var_lo,Var_hi,CV,CV_lo,CV_hi', ...
        [orders(:), (agg.mean.est + [0, -1, 1].*agg.mean.ci)/norm_mean, ...
         (agg.var.est + [0, -1, 1].*agg.var.ci)/norm_var, agg.cv.est + [0, -1, 1].*agg.cv.ci]);
    % theory file: MeanFrac/VarFrac are the exact large-N_CD limit values as text "n/d"
    % (calculate_moment_fractions.m), used as point labels in tikz/moments_vs_order.tex
    [frac_mu, frac_var] = calculate_moment_fractions(orders);
    fid = fopen(fullfile(out_dir, 'moments_vs_order_theory.csv'), 'w');
    fprintf(fid, 'Order,Mean,Var,CV,MeanFrac,VarFrac\n');
    for s = 1:S
        fprintf(fid, '%d,%.10g,%.10g,%.10g,%d/%d,%d/%d\n', orders(s), mu_th(s)/norm_mean, ...
            var_th(s)/norm_var, cv_th(s), frac_mu(s, 1), frac_mu(s, 2), frac_var(s, 1), frac_var(s, 2));
    end
    fclose(fid);

    % smooth continuum guide curve for m >= 0 (closed form with N', m real-valued)
    m_grid = (0:0.1:max(orders)).';
    mu_c = zeros(size(m_grid)); var_c = zeros(size(m_grid));
    for k = 1:numel(m_grid)
        c = cfg; c.compensation_order = m_grid(k);
        [mu_c(k), var_c(k)] = calculate_theoretical_moments_exact(c, 'full_compensation', 'closed_form');
    end
    local_write_csv(fullfile(out_dir, 'moments_vs_order_theory_continuum.csv'), ...
        'Order,Mean,Var,CV', [m_grid, mu_c/norm_mean, var_c/norm_var, sqrt(var_c)./mu_c]);

    fid = fopen(fullfile(out_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'script = experiments/compare_moments_vs_order.m\n');
    fprintf(fid, 'run_mode = %s\n', run_mode);
    fprintf(fid, 'date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'matlab_version = %s\n', version);
    fprintf(fid, 'replications_M = %d\n', M);
    fprintf(fid, 'symbols_per_replication = %g\n', plan.T);
    fprintf(fid, 'seeds = rng(%d + r), r = 1..%d\n', plan.seed_offset, M);
    fprintf(fid, 'orders = %s (Order -1 = LO-PC, 0 = CPR)\n', mat2str(orders));
    fprintf(fid, 'sigma2 = %.10g rad^2, N'' = %d, sigma2*N'' = %.10g (Mean unit), (sigma2*N'')^2 = %.10g (Var unit)\n', ...
        sigma2, N + 1, norm_mean, norm_var);
    fprintf(fid, 'simulation = model level (instantaneous power), per-run mean and centered variance after trimming %d symbols per edge\n', ...
        cfg.discard_symbols_analysis);
    fprintf(fid, 'bands = 95%% t-interval over %d independent replications (CV: per-run sqrt(var)/mean)\n', M);
    fprintf(fid, 'theory = exact discrete model (calculate_theoretical_moments_exact, method exact); continuum file = closed form with N'', real-valued m\n');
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
    fprintf('CSV exported to %s\n', out_dir);
else
    fprintf('save_results = false: nothing written to disk (set save_results = true at the top of the script to export).\n');
end

%% Local functions
function local_write_csv(path, header, data)
%LOCAL_WRITE_CSV Comma-separated text file with a one-line header.
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', header);
    format = [repmat('%.10g,', 1, size(data, 2)-1), '%.10g\n'];
    fprintf(fid, format, data.');
    fclose(fid);
end
