%COMPARE_AKF_SCHEMES Simulated vs. theoretical AKF of the instantaneous
%EEPN distortion power for LO phase cancellation, CPR and order-m
%polynomial compensation (model level only).
%
%   This is "Level 1" of compare_CPR_AKF.m (top-left panel there),
%   extended from CPR to all compensation schemes of
%   Tex_Code/tex_files/09_derivation.tex. For every replication one LO
%   phase path is generated directly (same two lines as
%   generate_received_symbols.m; no Tx/channel/Rx chain) and fed to the
%   model functions
%     calculate_EEPN_distortion_power_LO_phase_cancellation.m (LO-PC),
%     calculate_EEPN_distortion_power_CPR.m                   (CPR, m = 0),
%     calculate_EEPN_distortion_power_full_compensation.m     (order m).
%   All schemes share the same phase paths within a replication; the
%   uncertainty bands come from independent replications only
%   (Code/README.md).
%
%   Theory: calculate_theoretical_akf.m, the exact discrete AKF derived in
%   Code/Derivations/akf_derivations.tex (Satz 1 with the scheme's Gram
%   matrix). The full signal chain ("Level 2" of compare_CPR_AKF.m) is
%   intentionally not part of this script yet.
%
%   Reference parameters match compare_CPR_modes.m / compare_CPR_AKF.m
%   (ECOC26 system model); orders m = 1, 2, 3 and m = 10 (the order of
%   compare_compensation_schemes.m).

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk (.mat in Code/results/, CSV in Tex_Code/data/)? Default false: a plain run
% only computes, prints and plots. Set to true deliberately for a (re-)export.
save_results = false;

%% Run mode and plan
% 'smoke' ~1-2 min, 'long' ~10-20 min (ask before running, see
% memory: MATLAB run duration).
run_mode = 'smoke';                          % 'smoke' | 'long'

switch run_mode
    case 'smoke'
        plan.M = 8;    plan.T = 2e6;         % replications, symbols per replication
        plan.seed_offset = 200000;
    case 'long'
        plan.M = 100;  plan.T = 5e6;
        plan.seed_offset = 300000;
    otherwise
        error('Unknown run_mode "%s".', run_mode);
end
plan.num_lags = 61;                          % lag grid for the simulated AKF
plan.max_lag_over_N = 1.5;                   % lags 0 ... max_lag_over_N*N_CD

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (the model does not use it; kept for init_parameter)

%% Parameters (same as compare_CPR_modes.m)
cfg.oversampling_factor = 2;                % Oversampling factor
cfg.num_transmission_symbols = plan.T;      % Symbols per replication

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;
N = cfg.CD_memory;

% label, model function, theory scheme, polynomial order
schemes = {
    'LO-PC',       @calculate_EEPN_distortion_power_LO_phase_cancellation, 'LO_phase_cancellation', NaN
    'CPR (m = 0)', @calculate_EEPN_distortion_power_CPR,                   'CPR',                   0
    'm = 1',       @calculate_EEPN_distortion_power_full_compensation,     'full_compensation',     1
    'm = 2',       @calculate_EEPN_distortion_power_full_compensation,     'full_compensation',     2
    'm = 3',       @calculate_EEPN_distortion_power_full_compensation,     'full_compensation',     3
    'm = 10',      @calculate_EEPN_distortion_power_full_compensation,     'full_compensation',     10
    };
S = size(schemes, 1);
cfg_s = cell(S, 1);
for s = 1:S
    cfg_s{s} = cfg;
    if ~isnan(schemes{s, 4})
        cfg_s{s}.compensation_order = schemes{s, 4};
    end
end

fprintf('run_mode = %s: N_CD = %d, M = %d replications x %d symbols\n', run_mode, N, plan.M, plan.T);

lags = unique(round(linspace(0, plan.max_lag_over_N*N, plan.num_lags)));

%% Theory (exact discrete) and self-check against explicit matrices
akf_th = zeros(S, numel(lags));
mu_th = zeros(S, 1);
for s = 1:S
    [akf_th(s, :), mu_th(s)] = calculate_theoretical_akf(lags, cfg_s{s}, schemes{s, 3});
end

N_small = 14; lags_small = 0:N_small+2;
cfg_small = struct('CD_memory', N_small, 'linewidth', 1/(2*pi), 'symbol_rate', 1);
for s = 1:S
    cs = cfg_small;
    m = schemes{s, 4};
    if ~isnan(m), cs.compensation_order = m; end
    if m > 3, continue; end                  % monomial Vandermonde of the brute force is ill-conditioned for m = 10
    a = calculate_theoretical_akf(lags_small, cs, schemes{s, 3});
    b = brute_force_akf(schemes{s, 3}, N_small, m, lags_small);
    dev = max(abs(a - b)./b);
    assert(dev < 1e-10, 'Theory for %s disagrees with explicit matrices (%.2e).', schemes{s, 1}, dev);
end
fprintf('Theory self-check vs. explicit matrices (N = %d) passed.\n', N_small);

%% Simulation: shared LO phase paths, all schemes per replication
M = plan.M;
discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);
raw = zeros(M, numel(lags), S);
means = zeros(M, S);
t_scheme = zeros(1, S);

tic;
for r = 1:M
    rng(plan.seed_offset + r);
    Rx_delta_phi = sqrt(cfg.sigma2_LO)*randn(plan.T*cfg.oversampling_factor, 1);
    Rx_phi = cumsum(Rx_delta_phi) + 2*pi*rand(1);
    for s = 1:S
        t0 = tic;
        x = discard(schemes{s, 2}(Rx_phi, cfg_s{s}));
        [raw(r, :, s), means(r, s)] = estimate_akf(x, lags);
        t_scheme(s) = t_scheme(s) + toc(t0);
    end
end
elapsed = toc;
fprintf('Simulation: %.1f s total (%.2f s/replication); per scheme [s]: %s\n', ...
    elapsed, elapsed/M, sprintf('%.1f ', t_scheme));

%% Numbers: simulation vs. theory
plateau = lags >= N;
agg = cell(S, 1);
fprintf('\n%-12s %10s %10s %10s %10s %10s\n', 'scheme', 'mean', 'C(0)', 'plateau', 'rms AKF', 'max|z|');
for s = 1:S
    agg{s} = aggregate_akf(raw(:, :, s), means(:, s));
    a = agg{s};
    C0_th = akf_th(s, 1) - mu_th(s)^2;
    z = (a.raw_mean - akf_th(s, :))./a.raw_se;
    fprintf('%-12s %+9.2f%% %+9.2f%% %+9.2f%% %9.2f%% %10.2f\n', schemes{s, 1}, ...
        100*(a.pooled_mean/mu_th(s) - 1), 100*(a.cov_mean(1)/C0_th - 1), ...
        100*(mean(a.raw_mean(plateau))/mu_th(s)^2 - 1), ...
        100*sqrt(mean((a.raw_mean./akf_th(s, :) - 1).^2)), max(abs(z)));
end
fprintf(['(relative deviations of the replication mean from the exact theory; z = deviation/SE,\n' ...
    ' SE from %d independent replications; z-values are correlated across lags.)\n'], M);
fprintf('Typical relative SE of the mean power: %s\n', ...
    sprintf('%.2f%% ', 100*std(means, 0, 1)./sqrt(M)./mu_th.'));

%% Plot 1: raw AKF per scheme (the top-left panel of compare_CPR_AKF.m)
col = lines(1);
figure('Name', 'AKF of the EEPN distortion power: simulation vs. theory');
tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
title(tl, sprintf('Instantaneous \\sigma^2_{EEPN}, raw AKF (N_{CD} = %d, M = %d runs x %.0e symbols)', ...
    N, M, plan.T), 'Interpreter', 'tex');
for s = 1:S
    nexttile; hold on;
    a = agg{s};
    fill([lags, fliplr(lags)], [a.raw_mean - a.raw_ci, fliplr(a.raw_mean + a.raw_ci)], col, ...
        'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    h_sim = plot(lags, a.raw_mean, '-o', 'Color', col, 'LineWidth', 1.5, 'MarkerSize', 3);
    h_th = plot(lags, akf_th(s, :), 'k--', 'LineWidth', 2);
    yline(mu_th(s)^2, '-', 'Color', [0.6 0.6 0.6]);
    xline(N, '-', 'Color', [0.6 0.6 0.6]);
    xlim([0, lags(end)]);
    xlabel('Lag \Delta (symbols)'); ylabel('\Phi(\Delta) (rad^4)');
    title(schemes{s, 1});
    if s == 1
        legend([h_sim, h_th], {'Sim (mean, 95% CI)', 'Theory (exact)'}, 'Location', 'northeast');
    end
    grid on;
end

%% Plot 2: normalized autocovariance, all schemes
figure('Name', 'Normalized autocovariance: simulation vs. theory'); hold on;
cols = lines(S);
h = gobjects(S, 1);
for s = 1:S
    rho_th = (akf_th(s, :) - mu_th(s)^2)/(akf_th(s, 1) - mu_th(s)^2);
    h(s) = plot(lags/(N+1), agg{s}.rho_mean, 'o', 'Color', cols(s, :), 'MarkerSize', 4);
    plot(lags/(N+1), rho_th, '-', 'Color', cols(s, :), 'LineWidth', 1.5);
end
xlabel('\Delta/(N_{CD}+1)'); ylabel('\rho(\Delta) = C(\Delta)/C(0)');
legend(h, schemes(:, 1), 'Location', 'northeast');
title('Markers: simulation (per-run centered), lines: exact theory');
grid on; xlim([0, lags(end)/(N+1)]);

%% Save results
if save_results
    results_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
    if ~exist(results_dir, 'dir')
        mkdir(results_dir);
    end
    results = struct('run_mode', run_mode, 'plan', plan, 'cfg', cfg, 'matlab_version', version(), ...
        'schemes', {schemes(:, [1 3 4])}, 'lags', lags, 'akf_theory', akf_th, 'mu_theory', mu_th, ...
        'raw', raw, 'means', means);
    results_file = fullfile(results_dir, sprintf('compare_AKF_schemes_%s_%s_%s.mat', run_mode, system_name, ...
        char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
    save(results_file, 'results');
    fprintf('Saved %s\n', results_file);
else
    fprintf('save_results = false: nothing written to disk (set save_results = true at the top of the script to export).\n');
end

%% Local functions
function [akf, m] = estimate_akf(x, lags)
%ESTIMATE_AKF Raw AKF estimate mean(x(l)*x(l+d)) over all overlapping
%   pairs for each lag d, plus the sample mean m.
    x = x(:);
    akf = zeros(1, numel(lags));
    for k = 1:numel(lags)
        d = lags(k);
        akf(k) = (x(1+d:end)'*x(1:end-d))/(numel(x) - d);
    end
    m = mean(x);
end

function s = aggregate_akf(raw, means)
%AGGREGATE_AKF Mean and 95% t-confidence band over replications for the
%   raw AKF; rho from per-run centered autocovariances (see
%   compare_CPR_AKF.m for why per-run centering is used).
    M = size(raw, 1);
    tq = tinv(0.975, M-1);
    cov_r = raw - means.^2;
    s.pooled_mean = mean(means);
    s.raw_mean = mean(raw, 1);
    s.raw_se = std(raw, 0, 1)/sqrt(M);
    s.raw_ci = tq*s.raw_se;
    s.cov_mean = mean(cov_r, 1);
    s.rho_mean = mean(cov_r./cov_r(:, 1), 1);
end

function phi = brute_force_akf(scheme, N, m, lags)
%BRUTE_FORCE_AKF phi(D)/sigma^4 from the explicit residual maps of
%   09_derivation.tex and Satz 1 of akf_derivations.tex.
    D = triu(ones(N+1, N));
    switch scheme
        case 'LO_phase_cancellation'
            Mh = N/2; DM = triu(ones(Mh));
            H = [DM, zeros(Mh); zeros(1, N); zeros(Mh), -DM.'];
        case 'CPR'
            H = (eye(N+1) - ones(N+1)/(N+1))*D;
        case 'full_compensation'
            u = (0:N).'/N; V = u.^(0:m);
            H = (eye(N+1) - V*((V.'*V)\V.'))*D;
    end
    A = (H.'*H)/(N+1);
    phi = zeros(size(lags));
    for k = 1:numel(lags)
        d = lags(k); Ssum = 0;
        if d < N
            Ssum = sum(sum(A(1:N-d, 1:N-d).*A(1+d:N, 1+d:N)));
        end
        phi(k) = trace(A)^2 + 2*Ssum;
    end
end
