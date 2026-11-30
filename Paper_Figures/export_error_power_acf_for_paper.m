%EXPORT_ERROR_POWER_ACF_FOR_PAPER ACF and PSD of the instantaneous EEPN error power |e_l|^2
%(Sec. VIII-A of the shared paper) for LO-PC, CPR (P = 0), timing recovery (P = 1) and higher-order
%PC (P = AF_order = 8; Paper_Figures version, 2026-11-26):
%full-chain simulation with Gaussian symbols versus theory C(dl) + J(dl).
%
%   Simulation: generate_received_symbols with circularly-symmetric complex Gaussian symbols
%   (kappa = 2), genie-aided ('phase_based') compensation, e_l = y_l - x_l. Per run, the
%   autocovariance of |e_l|^2 (run mean removed) and the Welch PSD of |e_l|^2 are averaged.
%   Theory: covariance C(dl) of the EEPN distortion power exact (calculate_theoretical_akf);
%   J(dl) = E{|(1/N_CD) sum_k theta1(f_k) theta2(f_k) exp(-j2pi k dl/N_CD)|^2} (kappa = 2),
%   evaluated by Monte Carlo over LO phase windows (residual phase on the grid f_k,
%   theta_l(f_k) = phi_{l-k} minus the least-squares fit of order P, LO-PC: minus phi_l).
%   Console checks: continuum closed forms of C(dl) (paper table) against the exact C.
%
%   Normalization: ACF (R(dl) - E^2)/E^2 = (C + J)/E^2 with the exact mean E; PSD
%   S(nu)/(sigma_ph^4 N_CD^2 tau_CD) over nu*tau_CD, tau_CD = N_CD T_sym.
%   Paper_Figures version: additionally <scheme>_acf_lonorm.csv (R/E_LO^2 over the lag) and
%   <scheme>_psd_lonorm_{theory,simulation}.csv (S/(E_LO^2 tau_CD) over nu*tau_CD), with E_LO the
%   mean EEPN distortion power of LO-PC. EEPN_ACF_DIR sets the output folder.
%
%   Output (only if save_results): Tex_Code/data/error_power_acf/
%     <scheme>_acf_simulation.csv, <scheme>_acf_theory.csv   Lag,NormACF   (theory also NormC, NormJ)
%     <scheme>_psd_simulation.csv, <scheme>_psd_theory.csv   NormFrequency,NormPSD (theory also NormC, NormJ)
%     run_parameters.txt
%   Profile via EEPN_ACF_PROFILE = smoke (default, 1 run of 1e6 symbols) | production;
%   EEPN_ACF_SAVE=1 sets save_results.

clear; close all;
addpath('..'); addpath('../configs');

save_results = strcmp(getenv('EEPN_ACF_SAVE'), '1');
profile = getenv('EEPN_ACF_PROFILE'); if isempty(profile), profile = 'smoke'; end
switch profile
    case 'smoke',      num_runs = 1; num_symbols = 1e6; num_J_windows = 400;
    case 'production', num_runs = 8; num_symbols = 2e6; num_J_windows = 800;
    otherwise, error('Unknown profile %s', profile);
end
rng(11);

%% System configuration
cfg = system_config('Terrestrial');
cfg.oversampling_factor = 2;
cfg.RRC_roll_off = 0.01;
cfg.RRC_span = 200;
cfg.num_transmission_symbols = num_symbols;
cfg.compensation_filter_taps = 60;           % needed by apply_block_fdpe_filter (TR)
cfg.compensation_block_length = 1000;
cfg.compensation_block_overlap = 0.95;
cfg = init_parameter(cfg);

N = cfg.CD_memory; N_CD = N + 1; M = N/2;
R_sym = cfg.symbol_rate; T_sym = 1/R_sym; tau_CD = N_CD*T_sym;
sigma2_ph = 2*pi*cfg.linewidth/R_sym;
discard = max(2*N, cfg.compensation_block_length);
AF_order = 8;
schemes = {'LOPC', 'CPR', 'TR', 'AF'};
order = [NaN 0 1 AF_order];
S_n = numel(schemes);
psd_norm = sigma2_ph^2*N_CD^2*tau_CD;

lags_exp = unique([0:40, round(logspace(log10(41), log10(1.5*N_CD), 160))]).';
lags_lin = unique([0:10, round(linspace(0, 1.5*N, 241))]).';   % raw ACF in the style of the former figure
L_seg = 16*N_CD; nfft = 2^nextpow2(2*L_seg); win = hann(L_seg, 'periodic');
nu_w = (0:nfft/2).'*R_sym/nfft;

fprintf('%s profile: N_CD = %d, %d run(s) x %.0e symbols\n', profile, N_CD, num_runs, num_symbols);

%% Theory: C exact, mean
C = zeros(N+1, S_n); mu = zeros(1, S_n);
for s = 1:S_n
    switch s
        case 1, [akf, mu(s)] = calculate_theoretical_akf(0:N, cfg, 'LO_phase_cancellation');
        case 2, [akf, mu(s)] = calculate_theoretical_akf(0:N, cfg, 'CPR');
        case 3, c3 = cfg; c3.compensation_order = 1; [akf, mu(s)] = calculate_theoretical_akf(0:N, c3, 'full_compensation');
        case 4, c4 = cfg; c4.compensation_order = AF_order; [akf, mu(s)] = calculate_theoretical_akf(0:N, c4, 'full_compensation');
    end
    C(:, s) = akf(:) - mu(s)^2; C(end, s) = 0;
end
% Continuum closed forms (paper table), s = 1 - |dl|/N_CD
sv = 1 - (0:N).'/N_CD;
Ccf = zeros(N+1, 3);
Ccf(:, 1) = (sv >= 0.5).*((2*sv-1).^4 + 1 - 8*(1-sv).^4)/48 + (sv < 0.5).*sv.^4/6;
Ccf(:, 2) = sv.^4.*(15 - 18*sv + 5*sv.^2)/90;
Ccf(:, 3) = sv.^4.*(1/6 - 4*sv/5 + 14*sv.^2/9 - 32*sv.^3/21 + 47*sv.^4/60 - sv.^5/5 + sv.^6/50);
Ccf = Ccf*sigma2_ph^2*N_CD^2;
for s = 1:3
    fprintf('C closed form vs exact (%s): max dev %.1e rel. to C(0)\n', schemes{s}, max(abs(Ccf(:, s) - C(:, s)))/C(1, s));
end

%% Theory: J(dl) by Monte Carlo over LO phase windows (kappa = 2)
tic;
J_max = round(N_CD/4);                       % the DFT on the grid f_k is cyclic; J is negligible beyond (~1e-7 J(0))
lags_J = unique([0:100, round(logspace(log10(101), log10(J_max), 30))]).';
Q = orthonormal_polynomials(M, AF_order);
k = (-M:M).';
J = zeros(numel(lags_J), S_n);
batch = 200;
for b = 1:ceil(num_J_windows/batch)
    pos = N_CD + (0:batch-1)*M;                                  % window centres l1, half a window apart
    phi = cumsum(sqrt(sigma2_ph)*randn(pos(end) + 2*N_CD, 1));
    T1 = phi(pos - k);                                           % N_CD x batch, row k+M+1 <-> phi_{l-k}
    r1 = cell(S_n, 1);
    for s = 1:S_n, r1{s} = residual(T1, phi(pos).', order(s), Q); end
    for il = 1:numel(lags_J)
        d = lags_J(il);
        T2 = phi(pos + d - k);
        ex = exp(-1j*2*pi*k*d/N_CD).'/N_CD;
        for s = 1:S_n
            r2 = residual(T2, phi(pos + d).', order(s), Q);
            J(il, s) = J(il, s) + sum(abs(ex*(r1{s}.*r2)).^2);
        end
    end
end
J_mc0 = J(1, :)/(ceil(num_J_windows/batch)*batch);
J = J./J(1, :).*(mu.^2 + C(1, :));      % control variate: J(0) = E{sigma^4} = E^2 + C(0) exactly (kappa = 2)
fprintf('J(dl) Monte Carlo (%d windows): %.1f s; MC J(0)/E{sigma^4} = %s\n', ...
    ceil(num_J_windows/batch)*batch, toc, mat2str(J_mc0./(mu.^2 + C(1, :)), 3));
for dd = [1 2 3 5 10 20 50 100 300 1000]
    fprintf('  J(%4d)/J(0) = %s\n', dd, mat2str(interp1(lags_J, J, dd)./J(1, :), 3));
end

%% Simulation: full chain, Gaussian symbols
tic;
raw_sim = zeros(numel(lags_lin), S_n, num_runs);
acf_sim = zeros(numel(lags_exp), S_n); S_sim = zeros(nfft/2+1, S_n); mean_sim = zeros(num_runs, S_n);
for r = 1:num_runs
    cfg.Tx_symbols = (randn(num_symbols, 1) + 1j*randn(num_symbols, 1))/sqrt(2);
    [Rx, Tx, Rx_phi, Rx_up] = generate_received_symbols(cfg);
    y = cell(S_n, 1);
    y{1} = LO_phase_cancellation(Rx, Rx_phi, cfg);
    c2 = cfg; c2.CPR_mode = 'phase_based'; y{2} = CPR(Rx, Tx, Rx_phi, c2);
    c3 = cfg; c3.timing_recovery_mode = 'phase_based'; y{3} = timing_recovery(Rx, Rx_up, Tx, Rx_phi, c3);
    c4 = cfg; c4.full_compensation_mode = 'phase_based'; c4.compensation_order = AF_order;
    y{4} = full_compensation(Rx, Tx, Rx_phi, c4);
    for s = 1:S_n
        e2 = abs(y{s}(discard+1:end-discard) - Tx(discard+1:end-discard)).^2;
        mean_sim(r, s) = mean(e2);
        x = e2 - mean(e2); n = numel(x);
        a = real(ifft(abs(fft(x, 2^nextpow2(2*n))).^2));
        acf_sim(:, s) = acf_sim(:, s) + a(lags_exp+1)./(n - lags_exp)/mean(e2)^2/num_runs;   % normalized per run
        araw = real(ifft(abs(fft(e2, 2^nextpow2(2*n))).^2));             % raw R(dl), not centered
        raw_sim(:, s, r) = araw(lags_lin+1)./(n - lags_lin);
        P = pwelch(x, win, L_seg/2, nfft, R_sym, 'twosided');
        S_sim(:, s) = S_sim(:, s) + P(1:nfft/2+1)/num_runs;
    end
end
fprintf('Chain simulation: %.1f s; mean sim/theory = %s\n', toc, mat2str(mean(mean_sim, 1)./mu, 4));

%% Normalized curves
lags_th = unique([0:200, round(logspace(log10(201), log10(1.5*N_CD), 300))]).';
Jt = interp1(lags_J, J, min(lags_th, J_max), 'pchip'); Jt(lags_th > J_max, :) = 0;
Ct = zeros(numel(lags_th), S_n); in = lags_th <= N; Ct(in, :) = C(lags_th(in)+1, :);
acf_th = (Ct + Jt)./mu.^2;
acf_simn = acf_sim;
% Raw ACF R(dl) (rad^4) on a linear lag grid: theory mu^2 + C + J and mu^2 + C, simulation with 95 % band
Jl = interp1(lags_J, J, min(lags_lin, J_max), 'pchip'); Jl(lags_lin > J_max, :) = 0;
Cl = zeros(numel(lags_lin), S_n); in = lags_lin <= N; Cl(in, :) = C(lags_lin(in)+1, :);
R_th = mu.^2 + Cl + Jl; RmJ_th = mu.^2 + Cl;
R_sim = mean(raw_sim, 3); R_ci = 1.96*std(raw_sim, 0, 3)/sqrt(num_runs);

% Theory PSDs on the Welch grid (DTFT of the covariances via FFT), then both theory and
% simulation averaged over the same logarithmic frequency bins (removes the fine ripples).
Jfull = interp1(lags_J, J, (0:N).', 'pchip', 0);
SC_w = zeros(nfft/2+1, S_n); SJ_w = SC_w;
for s = 1:S_n
    SC_w(:, s) = psd_grid(C(:, s), nfft, T_sym);
    SJ_w(:, s) = psd_grid(Jfull(:, s), nfft, T_sym);
end
edges = logspace(-2, log10(N_CD/2), 150); xw = nu_w*tau_CD;
x_sim = sqrt(edges(1:end-1).*edges(2:end)).'; S_simb = nan(numel(x_sim), S_n); SC = S_simb; SJ = S_simb;
for b = 1:numel(x_sim)
    m = xw >= edges(b) & xw < edges(b+1);
    if any(m)
        S_simb(b, :) = mean(S_sim(m, :), 1); SC(b, :) = mean(SC_w(m, :), 1); SJ(b, :) = mean(SJ_w(m, :), 1);
    end
end
keep = ~isnan(S_simb(:, 1)); x_sim = x_sim(keep); S_simb = S_simb(keep, :); SC = SC(keep, :); SJ = SJ(keep, :);
x_th = x_sim;

for s = 1:S_n
    fprintf('%s: acf(0) sim %.3f th %.3f | acf(1) %.3f %.3f | acf(5) %.3f %.3f | acf(N/2) %.3f %.3f\n', schemes{s}, ...
        acf_simn(1, s), acf_th(1, s), acf_simn(2, s), acf_th(2, s), acf_simn(6, s), acf_th(6, s), ...
        interp1(lags_exp, acf_simn(:, s), M), interp1(lags_th, acf_th(:, s), M));
end

%% Preview
figure('Name', 'ACF'); for s = 1:S_n, semilogx(max(lags_th, 0.5), acf_th(:, s)); hold on; semilogx(max(lags_exp, 0.5), acf_simn(:, s), 'o'); end; grid on;
figure('Name', 'PSD'); for s = 1:S_n, loglog(x_th, (SC(:, s) + SJ(:, s))/psd_norm); hold on; loglog(x_sim, S_simb(:, s)/psd_norm, '.'); end; grid on;

%% Export
if save_results
    out_dir = getenv('EEPN_ACF_DIR');
    if isempty(out_dir), out_dir = fullfile('..', '..', 'Tex_Code', 'data', 'error_power_acf'); end
    if ~isfolder(out_dir), mkdir(out_dir); end
    n_lo = mu(1)^2;                      % E_LO^2
    psd_lo = mu(1)^2*tau_CD;             % E_LO^2 tau_CD
    for s = 1:S_n
        write_csv(fullfile(out_dir, [schemes{s} '_acf_lonorm.csv']), ...
            {'Lag', 'R_theory', 'RminusJ_theory', 'Plateau', 'R_sim', 'R_sim_lo', 'R_sim_hi'}, ...
            [lags_lin [R_th(:, s) RmJ_th(:, s) repmat(mu(s)^2, numel(lags_lin), 1) R_sim(:, s) R_sim(:, s) - R_ci(:, s) R_sim(:, s) + R_ci(:, s)]/n_lo]);
        write_csv(fullfile(out_dir, [schemes{s} '_psd_lonorm_simulation.csv']), {'NormFrequency', 'NormPSD'}, [x_sim S_simb(:, s)/psd_lo]);
        write_csv(fullfile(out_dir, [schemes{s} '_psd_lonorm_theory.csv']), {'NormFrequency', 'NormPSD', 'NormC', 'NormJ'}, ...
            [x_th (SC(:, s) + SJ(:, s))/psd_lo SC(:, s)/psd_lo SJ(:, s)/psd_lo]);
        write_csv(fullfile(out_dir, [schemes{s} '_acf_simulation.csv']), {'Lag', 'NormACF'}, [lags_exp acf_simn(:, s)]);
        write_csv(fullfile(out_dir, [schemes{s} '_acf_theory.csv']), {'Lag', 'NormACF', 'NormC', 'NormJ'}, ...
            [lags_th acf_th(:, s) Ct(:, s)/mu(s)^2 Jt(:, s)/mu(s)^2]);
        write_csv(fullfile(out_dir, [schemes{s} '_raw_acf.csv']), ...
            {'Lag', 'R_theory', 'RminusJ_theory', 'Plateau', 'R_sim', 'R_sim_lo', 'R_sim_hi'}, ...
            [lags_lin R_th(:, s) RmJ_th(:, s) repmat(mu(s)^2, numel(lags_lin), 1) R_sim(:, s) R_sim(:, s) - R_ci(:, s) R_sim(:, s) + R_ci(:, s)]);
        write_csv(fullfile(out_dir, [schemes{s} '_psd_simulation.csv']), {'NormFrequency', 'NormPSD'}, [x_sim S_simb(:, s)/psd_norm]);
        write_csv(fullfile(out_dir, [schemes{s} '_psd_theory.csv']), {'NormFrequency', 'NormPSD', 'NormC', 'NormJ'}, ...
            [x_th (SC(:, s) + SJ(:, s))/psd_norm SC(:, s)/psd_norm SJ(:, s)/psd_norm]);
    end
    fid = fopen(fullfile(out_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'Written by Code/Paper_Figures/export_error_power_acf_for_paper.m (%s) on %s\n', profile, char(datetime('now')));
    fprintf(fid, 'cases: LO-PC, CPR (P = 0), TR (P = 1), higher-order PC (P = %d), file prefix AF\n', AF_order);
    fprintf(fid, 'lonorm files: R/E_LO^2 and S/(E_LO^2 tau_CD), E_LO = %.6g rad^2 (mean EEPN distortion power of LO-PC)\n', mu(1));
    fprintf(fid, 'means relative to LO-PC: %s\n', mat2str(mu/mu(1), 5));
    fprintf(fid, 'Terrestrial, N_CD = %d, R_sym = %g Bd, linewidth = %g Hz; Gaussian symbols, genie (phase_based) LO-PC/CPR/TR\n', N_CD, R_sym, cfg.linewidth);
    fprintf(fid, 'simulation: %d runs x %g symbols (run mean removed), Welch Hann %d samples; J: %d MC windows; seed rng(11)\n', ...
        num_runs, num_symbols, L_seg, ceil(num_J_windows/batch)*batch);
    fprintf(fid, 'NormACF = (R(dl) - E^2)/E^2 = (C + J)/E^2; NormPSD = S(nu)/(sigma_ph^4 N_CD^2 tau_CD), NormFrequency = nu*tau_CD\n');
    fclose(fid);
    fprintf('Written to %s\n', out_dir);
else
    fprintf('save_results = false: nothing written.\n');
end

%% Local functions
function r = residual(T, phi_c, P, Q)
%RESIDUAL Residual phase on the grid: LO-PC (P = NaN) subtracts phi_l, order P the LS fit.
    if isnan(P)
        r = T - phi_c;
    else
        Qp = Q(:, 1:P+1);
        r = T - Qp*(Qp.'*T);
    end
end

function Q = orthonormal_polynomials(M, P)
    t = (-M:M).'/M;
    L = zeros(2*M+1, P+1); L(:, 1) = 1;
    if P >= 1, L(:, 2) = t; end
    for r = 2:P, L(:, r+1) = ((2*r-1)*t.*L(:, r) - (r-1)*L(:, r-1))/r; end
    [Q, ~] = qr(L, 0); Q = Q.*sign(sum(Q.*L, 1));
end

function S = psd_at(c, nu, T_sym)
%PSD_AT Two-sided PSD per Hz from the covariance c(d), d = 0..N (zero beyond).
    d = 1:numel(c)-1; S = zeros(size(nu));
    for i0 = 1:200:numel(nu)
        i = i0:min(i0+199, numel(nu));
        S(i) = T_sym*(c(1) + 2*cos(2*pi*nu(i)*T_sym*d)*c(2:end));
    end
end

function S = psd_grid(c, nfft, T_sym)
%PSD_GRID Two-sided PSD per Hz on nu = (0..nfft/2)/(nfft T_sym) from c(d), d = 0..N (zero beyond).
    F = fft([c(:); zeros(nfft - numel(c), 1)]);
    S = T_sym*(2*real(F(1:nfft/2+1)) - c(1));
end

function write_csv(file, header, data)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', strjoin(header, ','));
    fprintf(fid, [repmat('%.6g,', 1, size(data, 2)-1) '%.6g\n'], data.');
    fclose(fid);
end
