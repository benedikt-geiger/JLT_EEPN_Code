%COMPARE_CPR_AKF Compare the simulated autocorrelation function (AKF) of
%the EEPN distortion power after ideal CPR against the theoretical AKF
%derived in KnowledgeDataBase/BachelorStudi/HIWI.pdf (p. 6-12,
%"Derivation autocorrelation").
%
%   The process is sigma2_EEPN(l) = Var_{N_CD+1}(phi_l), the local phase
%   variance of the LO Wiener process over the CD-memory window (N_CD =
%   cfg.CD_memory), i.e. what calculate_EEPN_distortion_power_CPR returns
%   and what CPR_mode = 'phase_based' leaves behind as error power. The
%   AKF shown is the raw one, phi(D) = E{sigma2(l)*sigma2(l+D)}, which
%   levels off at mu^2 = (sigma^4*N_CD^2/36) for |D| >= N_CD (windows that
%   share no Wiener increment are independent); the mean-removed and
%   variance-normalized version is shown next to it.
%
%   Two levels of "simulation":
%     Level 1 (model)  sigma2_EEPN from the simulated LO phase path
%                      (calculate_EEPN_distortion_power_CPR), instantaneous,
%                      no block averaging. This is exactly what the
%                      derivation describes. The LO phase is generated
%                      directly (same two lines as generate_received_
%                      symbols.m; precedent: compare_CPR_modes_deep_tail.m)
%                      because no Tx symbols are needed.
%     Level 2 (chain)  full signal chain (generate_received_symbols -> CPR
%                      'phase_based' -> estimate_moving_error_power), whose
%                      error power is already a movvar over
%                      cfg.block_length_SNR_evaluation symbols. The
%                      theoretical AKF is therefore convolved with the
%                      triangular kernel of that moving window (HIWI.pdf
%                      p. 9 framework). The block-averaged model power of
%                      the SAME LO phase path is shown as an extra curve, so
%                      that the difference to the chain isolates the signal
%                      chain (Tx amplitudes, noise-like |e|^2 fluctuation)
%                      from the LO phase sampling noise.
%
%   Theory curves (calculate_theoretical_akf_CPR.m): 'closed_form' is the
%   PDF formula (integral approximation, relative error O(1/N_CD));
%   'exact' evaluates the same derivation without approximations.
%   'data_aided'/'blind' CPR are deliberately not included: their CPR
%   window (cfg.CPR_window_length) is not N_CD+1, so the derivation does not
%   apply to them 1:1.
%
%   The uncertainty bands come from independent replications only
%   (Code/README.md); overlapping-window samples within one run are
%   strongly autocorrelated and must not be counted as independent.
%
%   Reference parameters match compare_CPR_modes.m (ECOC26 system model,
%   Tex_Code/tex_files/02_system_model.tex).

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk (.mat in Code/results/, CSV in Tex_Code/data/)? Default false: a plain run
% only computes, prints and plots. Set to true deliberately for a (re-)export.
save_results = false;

%% Run mode and plan
% 'smoke' takes ~0.5 min, 'full' ~2-3 min, 'long' a few more minutes (Level 1
% carries ~1e9 symbols in total to shrink the Monte-Carlo error of the AKF
% level: with correlation length N_CD the standard error of the mean power
% is ~6*sqrt(N_CD/(63*T_total)), i.e. ~0.25 % at 1e9 symbols).
run_mode = 'long';                           % 'smoke' | 'full' | 'long'

switch run_mode
    case 'smoke'
        plan.M1 = 16;  plan.T1 = 4e6;        % Level 1: replications, symbols per replication
        plan.M2 = 8;   plan.T2 = 1e6;        % Level 2
        plan.seed_offset1 = 0;               % Level 1 replication r uses rng(seed_offset1 + r)
    case 'full'
        plan.M1 = 60;  plan.T1 = 5e6;
        plan.M2 = 24;  plan.T2 = 2e6;
        plan.seed_offset1 = 10000;           % disjoint from the other modes' seeds
    case 'long'
        plan.M1 = 200; plan.T1 = 5e6;
        plan.M2 = 24;  plan.T2 = 2e6;
        plan.seed_offset1 = 100000;
    otherwise
        error('Unknown run_mode "%s".', run_mode);
end
plan.seed_offset2 = 1000;                    % Level 2 replication r uses rng(seed_offset2 + r)
plan.num_lags = 61;                          % Lag grid points for the simulated AKF
plan.max_lag_over_N = 1.5;                   % Lags run over 0 ... max_lag_over_N*N_CD

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters (same as compare_CPR_modes.m)
cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = plan.T2;     % Level 2 sequence length (sizes cfg.t/cfg.f); Level 1 uses plan.T1 explicitly

cfg.CPR_mode = 'phase_aided';               % Ideal CPR: local mean of the true LO phase over N_CD+1 symbols
cfg.block_length_SNR_evaluation = 500;      % Moving-variance window for error-power estimation (Level 2)

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;

N = cfg.CD_memory;
L_block = cfg.block_length_SNR_evaluation;
sigma2_symbol = 2*pi*cfg.linewidth/cfg.symbol_rate;   % Wiener increment variance per symbol

fprintf('run_mode = %s: CD_memory N = %d symbols, discard = %d, block length L = %d\n', ...
    run_mode, N, cfg.discard_symbols_analysis, L_block);
assert(mod(N, 2) == 0, ['CD_memory is odd: the centered window of calculate_EEPN_distortion_power_CPR ' ...
    'then has N+2 samples instead of N+1; derive the effective N from the window before comparing.']);

lags = unique(round(linspace(0, plan.max_lag_over_N*N, plan.num_lags)));   % simulated-AKF lag grid (symbols)
lags_th = unique(round(linspace(0, plan.max_lag_over_N*N, 301)));         % dense grid for smooth theory curves

%% Theory
% Instantaneous EEPN power (Level 1)
akf_cf = calculate_theoretical_akf_CPR(lags_th, cfg, 'closed_form');
akf_ex = calculate_theoretical_akf_CPR(lags, cfg, 'exact');

lambda_CPR = calculate_theoretical_eigenvalues_CPR(cfg);
[mu_theory, var_theory] = calculate_theoretical_moments(lambda_CPR, cfg);   % independent route via eigenvalues
assert(cfg.system_noise_power < 1e-9*mu_theory, ...
    'The theoretical AKF excludes additive noise; keep cfg.snr high, i.e. do not use system_config(..., ''UseSNR'', true) (or extend the theory by the noise terms).');

mu2_cf = sigma2_symbol^2*N^2/36;                    % plateau of the closed form
mu2_ex = (N*(N+2)/(6*(N+1))*sigma2_symbol)^2;       % exact plateau, mu^2
rho_cf = (akf_cf - mu2_cf)/(akf_cf(1) - mu2_cf);
rho_ex = (akf_ex - mu2_ex)/(akf_ex(1) - mu2_ex);

% Block-averaged (Level 2): moving window of length L_block = triangular kernel on the AKF
akf_block_cf = block_average_akf(@(k) calculate_theoretical_akf_CPR(k, cfg, 'closed_form'), L_block, lags_th);
rho_block_cf = (akf_block_cf - mu2_cf)/(akf_block_cf(1) - mu2_cf);

%% Self-checks of the theory (no simulation involved)
N_small = 12;
cfg_small = struct('CD_memory', N_small, 'linewidth', 1/(2*pi), 'symbol_rate', 1);   % sigma2 = 1
lags_small = 0:N_small+3;
akf_small_exact = calculate_theoretical_akf_CPR(lags_small, cfg_small, 'exact');
akf_small_brute = brute_force_akf_unit(N_small, lags_small);
dev_brute = max(abs(akf_small_exact - akf_small_brute)./akf_small_brute);
assert(dev_brute < 1e-10, 'Exact AKF disagrees with brute-force matrix evaluation (max rel. dev. %.2e).', dev_brute);

assert(abs((akf_ex(1) - mu2_ex) - var_theory)/var_theory < 1e-8, ...
    'Exact phi(0)-mu^2 disagrees with the eigenvalue variance from calculate_theoretical_moments.');
assert(abs(sqrt(mu2_ex) - mu_theory)/mu_theory < 1e-10, 'Exact plateau disagrees with the eigenvalue mean.');
assert(abs(akf_ex(end) - mu2_ex)/mu2_ex < 1e-10, 'Exact AKF does not reach mu^2 for lag >= N_CD.');

dev_cf_ex = max(abs(calculate_theoretical_akf_CPR(lags, cfg, 'closed_form') - akf_ex)./akf_ex);
fprintf(['Theory self-checks passed: exact vs brute force (N=%d) %.1e, phi(0)-mu^2 vs eigenvalue variance ok.\n' ...
    'Closed form (PDF) vs exact at N=%d: max relative deviation %.2e (O(1/N)).\n'], ...
    N_small, dev_brute, N, dev_cf_ex);

%% Level 1: model AKF from independent LO-phase replications
M1 = plan.M1;
discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);

akf_raw1 = zeros(M1, numel(lags));
mean1 = zeros(M1, 1);

tic;
for r = 1:M1
    rng(plan.seed_offset1 + r);

    % Same phase-noise realization as generate_received_symbols.m, minus
    % the Tx/channel/Rx signal chain it also builds around it.
    Rx_delta_phi = sqrt(cfg.sigma2_LO)*randn(plan.T1*cfg.oversampling_factor, 1);
    Rx_phi = cumsum(Rx_delta_phi) + 2*pi*rand(1);

    x = discard(calculate_EEPN_distortion_power_CPR(Rx_phi, cfg));
    [akf_raw1(r, :), mean1(r)] = estimate_akf(x, lags);
end
elapsed1 = toc;
fprintf('Level 1: %d replications x %d symbols (%.1f s, %.2f s/replication)\n', ...
    M1, plan.T1, elapsed1, elapsed1/M1);

agg1 = aggregate_akf(akf_raw1, mean1);

%% Level 2: full signal chain, CPR 'phase_based', block-averaged error power
M2 = plan.M2;
CPR_modes = {'phase_based'};
cfg_builder = @(c, mode) setfield(c, 'CPR_mode', mode);
sim_fn = @(Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up, c) ...
    estimate_moving_error_power(CPR(Rx_symbols, Tx_symbols, Rx_phi, c), Tx_symbols, c);
% Block-averaged model power of the SAME phase path as the chain
% (blockModelPower in Code/README.md). The moving mean is taken here,
% before run_independent_replications trims the edges.
model_power_fn = @(phi, c) movmean(calculate_EEPN_distortion_power_CPR(phi, c), c.block_length_SNR_evaluation);

tic;
rep = run_independent_replications(cfg, M2, CPR_modes, cfg_builder, sim_fn, model_power_fn, plan.seed_offset2);
elapsed2 = toc;
fprintf('Level 2: %d replications x %d symbols (%.1f s, %.2f s/replication)\n', ...
    M2, plan.T2, elapsed2, elapsed2/M2);

akf_raw2_chain = zeros(M2, numel(lags));
akf_raw2_model = zeros(M2, numel(lags));
mean2_chain = zeros(M2, 1);
mean2_model = zeros(M2, 1);
for r = 1:M2
    [akf_raw2_chain(r, :), mean2_chain(r)] = estimate_akf(rep.sigma_sim{r, 1}, lags);
    [akf_raw2_model(r, :), mean2_model(r)] = estimate_akf(rep.sigma_model{r}, lags);
end
agg2_chain = aggregate_akf(akf_raw2_chain, mean2_chain);
agg2_model = aggregate_akf(akf_raw2_model, mean2_model);
clear rep;

%% Numbers: simulation vs. theory
akf_block_cf_on_lags = interp1(lags_th, akf_block_cf, lags);
plateau = lags >= N;

fprintf('\n--- Level 1 (instantaneous EEPN power, %d replications) ---\n', M1);
report_level('sim', agg1, mu_theory, var_theory, akf_ex, mu2_ex, plateau);
fprintf('\n--- Level 2 (block L=%d) chain, phase_based (%d replications) ---\n', L_block, M2);
report_level('chain', agg2_chain, mu_theory, [], akf_block_cf_on_lags, mu2_ex, plateau);
fprintf('\n--- Level 2 (block L=%d) block model, same phase paths (%d replications) ---\n', L_block, M2);
report_level('block model', agg2_model, mu_theory, [], akf_block_cf_on_lags, mu2_ex, plateau);
fprintf(['(z = (sim - theory)/SE over replications; z-values are correlated across lags, so the\n' ...
    ' fraction of |z| < t_(0.975) is a diagnostic, not a test.)\n']);

% Paired chain vs. block model (same LO phase paths, so the LO sampling
% noise cancels): what the signal chain itself changes.
tq2 = agg2_chain.tq;
paired_ci = @(d) [mean(d), tq2*std(d)/sqrt(numel(d))];
d_mean = paired_ci((mean2_chain - mean2_model)./mean2_model);
d_lag0 = paired_ci((akf_raw2_chain(:, 1) - akf_raw2_model(:, 1))./akf_raw2_model(:, 1));
d_plat = paired_ci(mean(akf_raw2_chain(:, plateau) - akf_raw2_model(:, plateau), 2)./mean(akf_raw2_model(:, plateau), 2));
fprintf(['\nPaired chain vs. block model (same phase paths), relative difference (95%% CI half-width):\n' ...
    '  mean power %+.2f%% (%.2f%%), AKF at lag 0 %+.2f%% (%.2f%%), AKF plateau %+.2f%% (%.2f%%)\n'], ...
    100*d_mean(1), 100*d_mean(2), 100*d_lag0(1), 100*d_lag0(2), 100*d_plat(1), 100*d_plat(2));

%% Plot
figure('Name', 'CPR: AKF of the EEPN distortion power');
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
title(tl, sprintf(['AKF of the EEPN distortion power after ideal CPR (N_{CD} = %d, block L = %d), ' ...
    'M_1 = %d, M_2 = %d independent runs'], N, L_block, M1, M2), 'Interpreter', 'tex');

col = lines(3);
gray = [0.6 0.6 0.6];

% (a) Level 1: raw AKF
nexttile; hold on;
h_sim = plot_band(lags, agg1.raw_mean, agg1.raw_ci, col(1, :));
h_cf = plot(lags_th, akf_cf, 'k--', 'LineWidth', 2);
h_ex = plot(lags, akf_ex, ':', 'Color', [0.85 0.1 0.1], 'LineWidth', 2.5);   % on top of the closed form: they differ by ~1e-4 at this N_CD
yline(mu2_ex, '-', 'Color', gray);
xline(N, '-', 'Color', gray);
xlim([0, lags(end)]);
xlabel('Lag \Delta (symbols)', 'Interpreter', 'tex'); ylabel('\phi_{\sigma^2\sigma^2}(\Delta) (rad^4)', 'Interpreter', 'tex');
legend([h_sim, h_cf, h_ex], {'Sim (mean, 95% CI)', 'Theory (HIWI.pdf, closed form)', 'Theory (exact, discrete)'}, ...
    'Interpreter', 'tex', 'Location', 'northeast');
title('Level 1: instantaneous \sigma^2_{EEPN}, raw AKF', 'Interpreter', 'tex');
grid on;

% (b) Level 1: normalized autocovariance
nexttile; hold on;
h_sim = plot_band(lags/N, agg1.rho_mean, agg1.rho_ci, col(1, :));
h_cf = plot(lags_th/N, rho_cf, 'k--', 'LineWidth', 2);
h_ex = plot(lags/N, rho_ex, ':', 'Color', [0.85 0.1 0.1], 'LineWidth', 2.5);
xlim([0, lags(end)/N]);
xlabel('\Delta / N_{CD}', 'Interpreter', 'tex'); ylabel('\rho(\Delta) = C(\Delta)/C(0)', 'Interpreter', 'tex');
legend([h_sim, h_cf, h_ex], {'Sim', 'Theory (closed form)', 'Theory (exact)'}, 'Interpreter', 'tex', 'Location', 'northeast');
title('Level 1: normalized autocovariance', 'Interpreter', 'tex');
grid on;

% (c) Level 2: raw AKF, block-averaged
nexttile; hold on;
h_chain = plot_band(lags, agg2_chain.raw_mean, agg2_chain.raw_ci, col(1, :));
h_model = plot_band(lags, agg2_model.raw_mean, agg2_model.raw_ci, col(2, :));
h_blk = plot(lags_th, akf_block_cf, 'k--', 'LineWidth', 2);
h_inst = plot(lags_th, akf_cf, '-', 'Color', gray, 'LineWidth', 1.5);
yline(mu2_ex, ':', 'Color', gray);
xline(N, '-', 'Color', gray);
xlim([0, lags(end)]);
xlabel('Lag \Delta (symbols)', 'Interpreter', 'tex'); ylabel('\phi(\Delta) (rad^4)', 'Interpreter', 'tex');
legend([h_chain, h_model, h_blk, h_inst], {'Sim: full chain (phase\_based)', 'Sim: block model, same phase path', ...
    'Theory, block-averaged', 'Theory, instantaneous'}, 'Interpreter', 'tex', 'Location', 'northeast');
title(sprintf('Level 2: block-averaged (L = %d), raw AKF', L_block), 'Interpreter', 'tex');
grid on;

% (d) Level 2: normalized autocovariance
nexttile; hold on;
h_chain = plot_band(lags/N, agg2_chain.rho_mean, agg2_chain.rho_ci, col(1, :));
h_model = plot_band(lags/N, agg2_model.rho_mean, agg2_model.rho_ci, col(2, :));
h_blk = plot(lags_th/N, rho_block_cf, 'k--', 'LineWidth', 2);
h_inst = plot(lags_th/N, rho_cf, '-', 'Color', gray, 'LineWidth', 1.5);
xlim([0, lags(end)/N]);
xlabel('\Delta / N_{CD}', 'Interpreter', 'tex'); ylabel('\rho(\Delta) = C(\Delta)/C(0)', 'Interpreter', 'tex');
legend([h_chain, h_model, h_blk, h_inst], {'Sim: full chain', 'Sim: block model', ...
    'Theory, block-averaged', 'Theory, instantaneous'}, 'Interpreter', 'tex', 'Location', 'northeast');
title('Level 2: normalized autocovariance', 'Interpreter', 'tex');
grid on;

%% Save results (configuration, seeds, MATLAB version, AKF estimates)
if save_results
    results_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
    if ~exist(results_dir, 'dir')
        mkdir(results_dir);
    end
    results.run_mode = run_mode; results.cfg = cfg; results.plan = plan;
    results.matlab_version = version(); results.lags = lags; results.lags_th = lags_th;
    results.theory = struct('akf_closed_form', akf_cf, 'akf_exact', akf_ex, 'akf_block_closed_form', akf_block_cf, ...
        'mu_theory', mu_theory, 'var_theory', var_theory);
    results.level1 = struct('raw', akf_raw1, 'mean', mean1);
    results.level2 = struct('raw_chain', akf_raw2_chain, 'mean_chain', mean2_chain, ...
        'raw_block_model', akf_raw2_model, 'mean_block_model', mean2_model);
    results_file = fullfile(results_dir, sprintf('compare_CPR_AKF_%s_%s_%s.mat', run_mode, system_name, ...
        char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
    save(results_file, 'results');
    fprintf('\nSaved %s\n', results_file);
else
    fprintf('save_results = false: nothing written to disk (set save_results = true at the top of the script to export).\n');
end

%% Local functions
function [akf, m] = estimate_akf(x, lags)
%ESTIMATE_AKF Raw (not mean-removed) AKF estimate mean(x(l)*x(l+d)) over
%   all N-d overlapping pairs for each lag d, plus the sample mean m.
    x = x(:);
    akf = zeros(1, numel(lags));
    for k = 1:numel(lags)
        d = lags(k);
        akf(k) = (x(1+d:end)'*x(1:end-d))/(numel(x) - d);     % = mean(x(1+d:end).*x(1:end-d)), without temporaries
    end
    m = mean(x);
end

function s = aggregate_akf(raw, means)
%AGGREGATE_AKF Mean and 95% confidence band over independent replications
%   (Student-t quantile, since M is small) for the raw AKF and the
%   variance-normalized autocovariance rho = C/C(0), with C = raw - m_r^2
%   and m_r each replication's own sample mean. The raw AKF of a run is
%   dominated by a common level error (its own mean estimate), which shifts
%   the whole curve; subtracting m_r^2 per run removes that common mode and
%   leaves a bias of about -Var(m_r) ~ -0.7*N_CD/T*C(0) (<= 1 %).
    M = size(raw, 1);
    assert(M >= 2, 'Need at least two replications for a confidence band.');
    m_pool = mean(means);
    cov_r = raw - means.^2;
    rho_r = cov_r./cov_r(:, 1);
    tq = tinv(0.975, M-1);
    s.M = M;
    s.pooled_mean = m_pool;
    s.tq = tq;
    s.raw_mean = mean(raw, 1);
    s.raw_se = std(raw, 0, 1)/sqrt(M);
    s.raw_ci = tq*s.raw_se;
    s.cov_mean = mean(cov_r, 1);
    s.rho_mean = mean(rho_r, 1);
    s.rho_ci = tq*std(rho_r, 0, 1)/sqrt(M);
end

function phi_B = block_average_akf(phi_fun, L, lags)
%BLOCK_AVERAGE_AKF AKF of the L-point moving mean of a stationary process
%   with AKF phi_fun(|k|) (HIWI.pdf p. 9): phi_B(D) = sum_{d=-(L-1)}^{L-1}
%   (L-|d|)/L^2 * phi(D+d), a convolution with a triangular kernel of unit
%   sum. The integer-lag grid is extended by L-1 beyond max(lags) so that
%   the convolution has no truncation effects at the requested lags.
    dmax = max(lags) + L - 1;
    k = -dmax:dmax;
    phi = phi_fun(abs(k));
    w = (L - abs(-(L-1):(L-1)))/L^2;
    phi_conv = conv(phi, w, 'same');
    phi_B = phi_conv(dmax + 1 + lags);
end

function h = plot_band(x, y, ci, color)
%PLOT_BAND Mean curve with a translucent confidence band; returns the
%   line handle (the band itself stays out of the legend).
    fill([x, fliplr(x)], [y - ci, fliplr(y + ci)], color, 'FaceAlpha', 0.25, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    h = plot(x, y, '-o', 'Color', color, 'LineWidth', 1.5, 'MarkerSize', 4);
end

function report_level(name, agg, mu_theory, var_theory, akf_ref, mu2_ref, plateau)
%REPORT_LEVEL Print mean, plateau, variance (Level 1 only) and z-score
%   diagnostics of a simulated AKF against its theory reference akf_ref.
    fprintf('%s: mean %.4e (theory mu %.4e, %+.2f%%)\n', name, agg.pooled_mean, mu_theory, ...
        100*(agg.pooled_mean/mu_theory - 1));
    plateau_sim = mean(agg.raw_mean(plateau));
    plateau_se = sqrt(mean(agg.raw_se(plateau).^2)/nnz(plateau));   % lags are correlated: optimistic lower bound
    fprintf('%s: plateau (lag >= N) %.4e vs mu^2 %.4e (%+.2f%%, SE >= %.2f%%)\n', name, plateau_sim, mu2_ref, ...
        100*(plateau_sim/mu2_ref - 1), 100*plateau_se/mu2_ref);
    if ~isempty(var_theory)
        fprintf('%s: C(0) %.4e vs theory variance %.4e (%+.2f%%)\n', name, agg.cov_mean(1), var_theory, ...
            100*(agg.cov_mean(1)/var_theory - 1));
    end
    z = (agg.raw_mean - akf_ref)./agg.raw_se;
    fprintf('%s: fraction of lags with |z| < %.2f: %.0f%%, max |z| = %.2f, rms relative deviation %.2f%%\n', ...
        name, agg.tq, 100*mean(abs(z) < agg.tq), max(abs(z)), 100*sqrt(mean(((agg.raw_mean - akf_ref)./akf_ref).^2)));
end

function akf = brute_force_akf_unit(N, lags)
%BRUTE_FORCE_AKF_UNIT phi(D)/sigma^4 from the explicit matrix A of
%   HIWI.pdf p. 2 (same A as compare_blocklength_TGN.m's build_A_CPR),
%   with Isserlis' theorem: (tr A)^2 + 2*sum_ij A_ij*A_{i+D,j+D}.
    D = triu(ones(N+1, N));
    E = ones(N+1);
    H = (eye(N+1) - E/(N+1))*D;
    A = (H.'*H)/(N+1);
    akf = zeros(size(lags));
    for k = 1:numel(lags)
        d = lags(k);
        S = 0;
        if N - d > 0
            S = sum(sum(A(1:N-d, 1:N-d).*A(1+d:N, 1+d:N)));
        end
        akf(k) = trace(A)^2 + 2*S;
    end
end
