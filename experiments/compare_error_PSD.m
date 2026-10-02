%COMPARE_ERROR_PSD PSDs of the overall EEPN error and of the phase
%distortion of each polynomial order, simulation against theory.
%
%   Companion to compare_timing_jitter_PSD.m and compare_phase_offset_PSD.m
%   (timing jitter and phase offset, following Balducci et al., JLT 2025,
%   KnowledgeDataBase/Paper/Balduci_jlt.pdf). This script asks whether the
%   overall error |y_l - x_l|^2 and the higher-order phase distortions have
%   the same PSD shape as those two. Derivation:
%   Code/Derivations/error_psd_closed_forms.tex.
%
%   Notation (Tex_Code/notation.tex): N_CD = cfg.CD_memory + 1 phase samples
%   in the CD window, N = N_CD - 1 = cfg.CD_memory increments, M = N/2,
%   sigma_ph^2 = 2*pi*linewidth/symbol_rate, tau_CD = N_CD/R_sym, order P,
%   temporal frequency nu in Hz. All PSDs are two-sided per Hz (the same
%   convention as pwelch(..., fs = symbol_rate, 'centered') in the two
%   companion scripts), mean removed, shown for nu > 0 on log-log axes.
%
%   Genie-aided quantities (true LO phase, no estimation noise):
%   1) Order-p phase distortion. With the discrete orthonormal polynomials
%      psi_p(k), k = -M..M, the LO-PC residual phase over the CD window
%      splits into the phase offset eps^phi_l = phi_l - mean_k phi_{l+k}
%      (order 0) and the orthogonal coefficients
%      z_{l,p} = N_CD^(-1/2)*sum_k psi_p(k)*phi_{l+k}, p >= 1, such that
%        sigma2_EEPN,l = (eps^phi_l)^2 + sum_{p>=1} z_{l,p}^2   (LO-PC),
%        sigma2_EEPN,l = sum_{p>P} z_{l,p}^2                     (order P).
%      eps^phi_l is the quantity of compare_phase_offset_PSD.m (r_ideal there),
%      and z_{l,1} = sqrt(S2/N_CD)*a1 with the slope a1 of
%      compare_timing_jitter_PSD.m and S2 = sum_k k^2, i.e. the timing jitter
%      up to a constant. Orders 0 and 1 therefore reproduce the two existing
%      theory curves exactly (checked below).
%      Theory: S(nu) = sigma_ph^2*|sum_j b_j exp(-j 2 pi nu j/R_sym)|^2/R_sym
%      with the increment filter b_j (cumulative sum of the window weights);
%      continuum: (2p+1)*j_p(pi nu tau_CD)^2 times the LO phase PSD.
%   2) Instantaneous EEPN power sigma2_EEPN,l (TGN model power) for LO-PC,
%      CPR (P = 0), TR (P = 1) and AF (P = AF_order). Theory: Fourier
%      transform of the exact covariance C(Delta l) of
%      calculate_theoretical_akf.m, which vanishes for |Delta l| >= N.
%   3) Observed error power |y_l - x_l|^2 of the full chain (genie-aided
%      'phase_based' compensation). Theory: the PSD of 2) plus a broadband
%      floor caused by the random data symbols,
%        S_floor = (3*mean_k(E{(eps^(P)_{l,k})^2}^2) + kappa_x*E{(sigma2_EEPN,l)^2})/R_sym,
%      with the variance profile E{(eps^(P)_{l,k})^2} of the residual phase
%      over the CD window (k = -M..M; for LO-PC eps = phi_{l+k} - phi_l) and
%      kappa_x = E{|x|^4} - 2 (-0.68 for 16QAM). The i.i.d. TGN model would
%      instead give E{(sigma2_EEPN,l)^2}/R_sym, which is printed for comparison.
%   4) Complex error y_l - x_l over the signal band. Theory: its PSD at
%      nu = f is E{(eps^(P)_{l,k})^2}/R_sym at k = f*N_CD/R_sym, i.e. the
%      variance profile of the residual phase across the band (V shape for
%      LO-PC, parabola for CPR).
%
%   Runtime ~2 min (Terrestrial, 8e6 phase samples + 2e6 symbol full chain).
%   Nothing is written to disk.

clear; close all;
addpath('..'); addpath('../configs');

rng(1);

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN)

%% Parameters (same as compare_compensation_schemes.m)
cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = 2e6;         % Full chain (level 2)
num_model_symbols = 8e6;                    % LO phase only (level 1), per path
num_model_runs = 1;                         % Independent level-1 paths (~55 s each); raise for smoother PSDs

cfg.compensation_filter_taps = 60;          % Needed by apply_block_fdpe_filter (TR and AF)
cfg.compensation_block_length = 1000;
cfg.compensation_block_overlap = 0.95;

AF_order = 10;                              % Paper's AF order P
orders_shown = 0:5;                         % Orders of the phase-distortion PSDs (0 = phase offset)
theory_lag_step = 4;                        % Lag step of the exact AF covariance (spline in between, error ~1e-7)

cfg = init_parameter(cfg);

N = cfg.CD_memory;                          % Paper N (increments in the CD window)
N_CD = N + 1;                               % Paper N_CD (phase samples)
M = N/2;
R_sym = cfg.symbol_rate;
tau_CD = N_CD/R_sym;
sigma2_ph = 2*pi*cfg.linewidth/R_sym;       % Increment variance at the symbol rate (not cfg.sigma2_LO)
discard = max(2*N, cfg.compensation_block_length);
P_max = max([AF_order, orders_shown]);
assert(mod(N, 2) == 0, 'cfg.CD_memory must be even (centred window with N_CD = N + 1 samples).');

fprintf('N_CD = %d (N = %d), tau_CD = %.2f ns, 1/tau_CD = %.2f MHz, sigma_ph^2 = %.3e rad^2\n', ...
    N_CD, N, 1e9*tau_CD, 1e-6/tau_CD, sigma2_ph);

% Welch settings. All covariances vanish beyond |lag| = N, so a segment that
% is long compared with N_CD sees the processes essentially unbiased; the
% expected Welch estimate is still computed exactly below (theory times the
% window autocorrelation in the lag domain) for the band-ratio checks.
L1 = 32*N_CD;  nfft1 = 2^nextpow2(2*L1);    % Level 1 (resolves the nulls of the order-p PSDs)
L2 = 16*N_CD;  nfft2 = 2^nextpow2(2*L2);    % Level 2 (fewer symbols, smooth power PSDs)
L_band = 8192;                              % Complex error over the signal band
nfft_th = 2^22;                             % Fine grid for the theory curves
win1 = hann(L1, 'periodic');
win2 = hann(L2, 'periodic');

%% Theory: order-p phase distortions
Q = orthonormal_polynomials(M, P_max);     % N_CD x (P_max+1), psi_p(k) on k = -M..M
order_acf = zeros(N+1, P_max+1);           % Covariance at lags 0..N of eps^phi (p = 0) and z_p
order_var = zeros(P_max+1, 1);
for p = 0:P_max
    b = increment_filter(Q(:, p+1), p, M);
    order_acf(:, p+1) = sigma2_ph*autocorrelation(b, N);
    order_var(p+1) = order_acf(1, p+1);
end
% Continuum variances: sigma_ph^2 N_CD/12 (order 0) and sigma_ph^2 N_CD/(2(2p-1)(2p+3)) (p >= 1)
p_vec = (1:P_max).';
order_var_cont = sigma2_ph*N_CD*[1/12; 1./(2*(2*p_vec-1).*(2*p_vec+3))];

%% Theory: instantaneous EEPN power
schemes = {'LO', 'CPR', 'TR', 'AF'};
scheme_label = {'LO-PC', 'CPR (P = 0)', 'TR (P = 1)', sprintf('AF (P = %d)', AF_order)};
scheme_order = [NaN, 0, 1, AF_order];      % Compensation order P (NaN: LO-PC)
power_acf = zeros(N+1, 4);
power_mean = zeros(4, 1);
tic;
for s = 1:4
    [power_acf(:, s), power_mean(s)] = power_covariance(cfg, schemes{s}, scheme_order(s), theory_lag_step);
end
fprintf('Exact power covariances: %.1f s\n', toc);

% Residual-phase variance profile over the CD window (units of sigma_ph^2) and the
% broadband floor of |y - x|^2 caused by the random data symbols
res_var = zeros(N_CD, 4);
res_var(:, 1) = abs((-M:M).');
for s = 2:4
    res_var(:, s) = residual_variance_profile(Q(:, 1:scheme_order(s)+1));
end
constellation = qammod((0:cfg.mod_order-1).', cfg.mod_order, 'UnitAveragePower', true);
kappa_x = mean(abs(constellation).^4) - 2;
trA = mean(res_var, 1).';
E_power_sq = (sigma2_ph*trA).^2 + power_acf(1, :).';          % E{sigma2_EEPN^2}
floor_th = (3*sigma2_ph^2*mean(res_var.^2, 1).' + kappa_x*E_power_sq)/R_sym;
floor_tgn = E_power_sq/R_sym;                                  % i.i.d. TGN prediction
assert(max(abs(sigma2_ph*trA./power_mean - 1)) < 1e-6, 'Variance profile and exact mean disagree.');

%% Theory on the fine grid (two-sided, per Hz, nu >= 0)
nu_th = (0:nfft_th/2).'*R_sym/nfft_th;
S_order_th = zeros(numel(nu_th), P_max+1);
for p = 0:P_max
    S_order_th(:, p+1) = psd_from_acf(order_acf(:, p+1), nfft_th, R_sym);
end
S_power_th = zeros(numel(nu_th), 4);
for s = 1:4
    S_power_th(:, s) = psd_from_acf(power_acf(:, s), nfft_th, R_sym);
end

%% Checks of the theory (no simulation)
x_th = nu_th/R_sym;                                            % cycles per symbol
mask = nu_th > 0 & nu_th*tau_CD < 30;
% Order 1 = Balducci Eq. (13) as adapted in compare_timing_jitter_PSD.m (half = M)
S2 = M*(M+1)*(2*M+1)/3;
num = 0.5*((M+1)*sin(2*M*pi*x_th) - M*sin(2*(M+1)*pi*x_th));
S_a1_balducci = sigma2_ph/(S2^2)*(1./(4*sin(pi*x_th).^2)).*(num./sin(pi*x_th).^2).^2/R_sym;
lvl = S_order_th(:, 2)/max(S_order_th(:, 2)) > 1e-8;
dev_timing = max(abs(S_order_th(mask & lvl, 2)*N_CD/S2./S_a1_balducci(mask & lvl) - 1));
% Order 0 = phase-offset residual of compare_phase_offset_PSD.m
H = sin(N_CD*pi*x_th)./(N_CD*sin(pi*x_th));
S_r = (1 - H).^2.*sigma2_ph./(4*sin(pi*x_th).^2)/R_sym;
dev_offset = max(abs(S_order_th(mask, 1)./S_r(mask) - 1));
% Continuum (spherical Bessel) forms of the order-p PSDs
dev_bessel = zeros(P_max+1, 1);
for p = 0:P_max
    Sc = psd_order_continuum(p, nu_th, tau_CD, sigma2_ph, R_sym);
    lvl = S_order_th(:, p+1)/max(S_order_th(:, p+1)) > 1e-6;
    dev_bessel(p+1) = max(abs(Sc(mask & lvl)./S_order_th(mask & lvl, p+1) - 1));
end
% Continuum closed forms of the power PSD (LO-PC, CPR)
dev_closed = zeros(2, 1);
for s = 1:2
    Sc = psd_power_closed_form(schemes{s}, nu_th, tau_CD, sigma2_ph, N_CD, R_sym);
    m = nu_th*tau_CD > 0.02 & nu_th*tau_CD < 30;
    dev_closed(s) = max(abs(Sc(m)./S_power_th(m, s) - 1));
end
% Parseval
dev_parseval = abs(2*sum(S_power_th(2:end-1, :), 1).'*R_sym/nfft_th + S_power_th(1, :).'*R_sym/nfft_th ...
    - power_acf(1, :).')./power_acf(1, :).';
fprintf('\n--- Theory checks ---\n');
fprintf('Order 1 vs Balducci Eq. (13) (symbol-rate adapted): max rel. dev. %.1e\n', dev_timing);
fprintf('Order 0 vs compare_phase_offset_PSD.m theory:       max rel. dev. %.1e\n', dev_offset);
fprintf('Order-p continuum (2p+1) j_p^2 vs exact, p = 0..%d:   max rel. dev. %.1e\n', P_max, max(dev_bessel));
fprintf('Variances exact vs continuum formula:                max rel. dev. %.1e\n', max(abs(order_var./order_var_cont - 1)));
fprintf('Power PSD closed forms (LO-PC, CPR) vs exact:        %.1e, %.1e\n', dev_closed);
fprintf('Power PSD Parseval (integral vs C(0)):               max rel. dev. %.1e\n', max(dev_parseval));

%% Level 1: LO phase only (model quantities)
% Independent LO phase paths, generated as in generate_received_symbols.m;
% the Welch PSDs, means and variances are averaged over the paths.
tic;
S_order_sim = zeros(nfft1/2+1, numel(orders_shown));
S_power_sim = zeros(nfft1/2+1, 4);
order_var_sim = zeros(P_max+1, 1);
power_model_mean = zeros(4, 1);
centre = (M+1:num_model_symbols-M).';
for i_run = 1:num_model_runs
    Rx_delta_phi = sqrt(cfg.sigma2_LO)*randn(num_model_symbols*cfg.oversampling_factor, 1);
    Rx_phi_model = cumsum(Rx_delta_phi) + 2*pi*rand(1);
    phi = Rx_phi_model(1:cfg.oversampling_factor:end);
    clear Rx_delta_phi

    power_model = zeros(num_model_symbols, 4);
    power_model(:, 1) = calculate_EEPN_distortion_power_LO_phase_cancellation(Rx_phi_model, cfg);
    power_model(:, 2) = calculate_EEPN_distortion_power_CPR(Rx_phi_model, cfg);
    power_model(:, 3) = calculate_EEPN_distortion_power_timing_recovery(Rx_phi_model, cfg);

    % Order coefficients by FFT filtering; window k = -M..M centred at l = n - M
    % (fftfilt output n uses phi(n-N .. n)). The AF power follows from the
    % orthogonal decomposition, sigma2_AF = sigma2_CPR - sum_{p=1}^{P} z_p^2.
    sum_sq = zeros(numel(centre), 1);
    for p = 0:P_max
        y = fftfilt(flipud(Q(:, p+1))/sqrt(N_CD), phi);
        y = y(N_CD:end);                               % z_{l,p} at l = centre
        if p == 0
            y = phi(centre) - y;                       % eps^phi_l = phi_l - window mean
        elseif p <= AF_order
            sum_sq = sum_sq + y.^2;
        end
        y = y(discard+1:end-discard);
        order_var_sim(p+1) = order_var_sim(p+1) + var(y)/num_model_runs;
        i_shown = find(orders_shown == p);
        if ~isempty(i_shown)
            S_order_sim(:, i_shown) = S_order_sim(:, i_shown) + welch_psd(y, win1, nfft1, R_sym)/num_model_runs;
        end
    end
    power_model(centre, 4) = power_model(centre, 2) - sum_sq;
    clear y sum_sq

    if i_run == 1
        % The decomposition against the codebase's own order-P model on a short segment
        seg_end = min(4e5, num_model_symbols);
        cfg_seg = cfg;
        cfg_seg.compensation_order = AF_order;
        p_af_ref = calculate_EEPN_distortion_power_full_compensation(Rx_phi_model(1:seg_end*cfg.oversampling_factor), cfg_seg);
        chk = (discard+1):(seg_end-discard);
        dev_af = max(abs(power_model(chk, 4) - p_af_ref(chk)))/mean(p_af_ref(chk));
        fprintf('\nAF decomposition vs calculate_EEPN_distortion_power_full_compensation: max dev. %.1e (rel. to mean)\n', dev_af);
        assert(dev_af < 1e-6, 'Orthogonal decomposition of the AF power disagrees with the codebase model.');
    end

    power_model = power_model(discard+1:end-discard, :);
    for s = 1:4
        S_power_sim(:, s) = S_power_sim(:, s) + welch_psd(power_model(:, s), win1, nfft1, R_sym)/num_model_runs;
    end
    power_model_mean = power_model_mean + mean(power_model, 1).'/num_model_runs;
    clear power_model phi Rx_phi_model
end
fprintf('Level 1 (%d x %.0e phase samples): %.1f s\n', num_model_runs, num_model_symbols, toc);

%% Level 2: full chain, genie-aided compensation
tic;
[Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up] = generate_received_symbols(cfg);
cut = @(x) x(discard+1:end-discard);

y_comp = cell(4, 1);
y_comp{1} = LO_phase_cancellation(Rx_symbols, Rx_phi, cfg);
cfg_c = cfg; cfg_c.CPR_mode = 'phase_based';
y_comp{2} = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg_c);
cfg_c = cfg; cfg_c.timing_recovery_mode = 'phase_based';
y_comp{3} = timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg_c);
cfg_c = cfg; cfg_c.full_compensation_mode = 'phase_based'; cfg_c.compensation_order = AF_order;
y_comp{4} = full_compensation(Rx_symbols, Tx_symbols, Rx_phi, cfg_c);

power_path = zeros(cfg.num_transmission_symbols, 4);           % Model power on the same LO phase path
power_path(:, 1) = calculate_EEPN_distortion_power_LO_phase_cancellation(Rx_phi, cfg);
power_path(:, 2) = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
power_path(:, 3) = calculate_EEPN_distortion_power_timing_recovery(Rx_phi, cfg);
power_path(:, 4) = calculate_EEPN_distortion_power_full_compensation(Rx_phi, cfg_c);

S_err_power = zeros(nfft2/2+1, 4);                             % PSD of |y - x|^2
S_path_power = zeros(nfft2/2+1, 4);                            % PSD of sigma2_EEPN on the same path
S_err = zeros(L_band, 4);                                      % PSD of y - x over the signal band
err_power_mean = zeros(4, 1);
for s = 1:4
    e = cut(y_comp{s}) - cut(Tx_symbols);
    err_power_mean(s) = mean(abs(e).^2);
    S_err_power(:, s) = welch_psd(abs(e).^2, win2, nfft2, R_sym);
    S_path_power(:, s) = welch_psd(cut(power_path(:, s)), win2, nfft2, R_sym);
    [S_err(:, s), f_band] = pwelch(e, hann(L_band, 'periodic'), L_band/2, L_band, R_sym, 'centered');
end
path_power_mean = mean(power_path(discard+1:end-discard, :), 1).';
clear y_comp power_path Rx_symbols Rx_symbols_up Rx_phi
fprintf('Level 2 (%.0e symbols, full chain): %.1f s\n', cfg.num_transmission_symbols, toc);

%% Expected Welch estimates (theory seen through the Welch window) and band ratios
nu1 = (0:nfft1/2).'*R_sym/nfft1;
nu2 = (0:nfft2/2).'*R_sym/nfft2;
rho1 = window_autocorrelation(win1, N);
rho2 = window_autocorrelation(win2, N);
bands = [0.05 0.2 0.5 1 2 5 10 20];                            % in units of 1/tau_CD
band_ratio = @(S_sim, S_th, nu) arrayfun(@(b) mean(S_sim(nu*tau_CD >= bands(b) & nu*tau_CD < bands(b+1))) ...
    /mean(S_th(nu*tau_CD >= bands(b) & nu*tau_CD < bands(b+1))), 1:numel(bands)-1);
band_head = strjoin(arrayfun(@(b) sprintf('%5.2g-%-5.2g', bands(b), bands(b+1)), 1:numel(bands)-1, 'UniformOutput', false), ' ');

fprintf('\n--- Simulation / expected Welch theory, averaged over bands of nu*tau_CD ---\n');
fprintf('%-34s %s\n', 'Quantity', band_head);
for i = 1:numel(orders_shown)
    p = orders_shown(i);
    S_ew = psd_from_acf(order_acf(:, p+1).*rho1, nfft1, R_sym);
    fprintf('%-34s %s\n', sprintf('Order %d (level 1)', p), sprintf('%11.3f ', band_ratio(S_order_sim(:, i), S_ew, nu1)));
end
for s = 1:4
    S_ew = psd_from_acf(power_acf(:, s).*rho1, nfft1, R_sym);
    fprintf('%-34s %s\n', ['Power ' scheme_label{s} ' (level 1)'], sprintf('%11.3f ', band_ratio(S_power_sim(:, s), S_ew, nu1)));
end
fprintf('Level 2: |y-x|^2 against the model power of the SAME LO phase path plus the floor (path noise cancels),\n');
fprintf('and the same-path model power against the theory (path noise only):\n');
for s = 1:4
    S_ew = psd_from_acf(power_acf(:, s).*rho2, nfft2, R_sym);
    fprintf('%-34s %s\n', ['|y-x|^2/(same path + floor) ' schemes{s}], ...
        sprintf('%11.3f ', band_ratio(S_err_power(:, s), S_path_power(:, s) + floor_th(s), nu2)));
    fprintf('%-34s %s\n', ['same-path power/theory ' schemes{s}], sprintf('%11.3f ', band_ratio(S_path_power(:, s), S_ew, nu2)));
end

fprintf('\n--- Means and variances ---\n');
for p = 0:P_max
    fprintf('Order %2d: var sim/theory %.3f, share of the LO-PC power %5.2f %%\n', p, ...
        order_var_sim(p+1)/order_var(p+1), 100*order_var(p+1)/power_mean(1));
end
for s = 1:4
    fprintf('%-12s mean power: theory %.4e, level 1 %+.2f %%, same path %+.2f %%, |y-x|^2 vs same path %+.2f %%\n', ...
        scheme_label{s}, power_mean(s), 100*(power_model_mean(s)/power_mean(s) - 1), ...
        100*(path_power_mean(s)/power_mean(s) - 1), 100*(err_power_mean(s)/path_power_mean(s) - 1));
end

fprintf('\n--- Broadband floor of the |y-x|^2 PSD (data symbols) ---\n');
% Estimated where the floor dominates but is still close to its value at nu = 0
% (it varies on the scale of R_sym, a few % at nu*tau_CD = 60). The EEPN part
% (theory) is subtracted; it decays only as nu^-2 for LO-PC, hence the higher
% band there. The floor scales with fourth moments of the phase path, so a
% single 2e6-symbol path scatters by ~+-10 %; with the realized moments of the
% path the formula was found ~5 % high (CPR, 3 paths).
for s = 1:4
    if strcmp(schemes{s}, 'LO')
        hf = nu2*tau_CD > 40 & nu2*tau_CD < 80;
    else
        hf = nu2*tau_CD > 10 & nu2*tau_CD < 20;
    end
    floor_sim = mean(S_err_power(hf, s) - psd_from_acf_at(power_acf(:, s), nu2(hf), R_sym));
    fprintf('%-12s sim %.3e /Hz, formula %.3e (ratio %.3f), i.i.d. TGN %.3e (ratio %.3f), S_power(0)/floor = %.1f dB\n', ...
        scheme_label{s}, floor_sim, floor_th(s), floor_sim/floor_th(s), ...
        floor_tgn(s), floor_sim/floor_tgn(s), 10*log10(S_power_th(1, s)/floor_th(s)));
end

fprintf('\n--- Complex error y - x over the signal band: sim / theory (residual-phase variance profile)/R_sym ---\n');
S_err_th = zeros(L_band, 4);
for s = 1:4
    S_err_th(:, s) = sigma2_ph/R_sym*interp1((-M:M).'/N_CD*R_sym, res_var(:, s), f_band, 'linear', 'extrap');
    m = abs(f_band) > 0.02*R_sym & abs(f_band) < 0.45*R_sym;
    fprintf('%-12s mean ratio %.3f (min %.3f, max %.3f over |f| in [0.02, 0.45] R_sym)\n', scheme_label{s}, ...
        mean(S_err(m, s)./S_err_th(m, s)), min(S_err(m, s)./S_err_th(m, s)), max(S_err(m, s)./S_err_th(m, s)));
end

%% Shape metrics of the theory
fprintf('\n--- Shapes (theory). Frequencies in units of 1/tau_CD = %.2f MHz ---\n', 1e-6/tau_CD);
fprintf('%-26s %10s %9s %21s %13s %13s\n', 'Quantity', 'Type', 'Peak at', 'Half-power band', 'Exponent low', 'Exponent high');
names = [arrayfun(@(p) sprintf('Order %d', p), orders_shown, 'UniformOutput', false), ...
    cellfun(@(c) ['Power ' c], scheme_label, 'UniformOutput', false)];
curves = [S_order_th(:, orders_shown+1), S_power_th];
for i = 1:numel(names)
    sh = shape_metrics(curves(:, i), nu_th*tau_CD);
    names{i} = strrep(names{i}, 'Order 0', 'Order 0 (phase offset)');
    names{i} = strrep(names{i}, 'Order 1', 'Order 1 (timing jitter)');
    fprintf('%-26s %10s %9.3f %10.3f - %-8.3f %+13.2f %+13.2f\n', names{i}, sh.type, sh.peak, ...
        sh.f_lo, sh.f_hi, sh.slope_low, sh.slope_high);
end
fprintf('(Exponent of nu in S ~ nu^a: low at nu*tau_CD ~ 0.06, high over nu*tau_CD in [20, 90].)\n');
dc = [scheme_label; num2cell(S_power_th(1, :)*R_sym/(sigma2_ph^2*N_CD^3))];
fprintf('Power PSD at nu = 0 in units of sigma_ph^4 N_CD^3/R_sym: %s(LO-PC 1/40, CPR 1/63, TR 5/4158)\n', ...
    sprintf('%s %.4e, ', dc{:}));

%% Figure 1: shape comparison (theory, normalized)
x_plot = [0.02, 100];
sel = nu_th*tau_CD >= x_plot(1) & nu_th*tau_CD <= x_plot(2);
colors_order = parula(numel(orders_shown) + 1);
colors_power = lines(4);

tex = {'Interpreter', 'latex'};               % paper notation (\mathrm subscripts, \ell)
order_names = [{'Order 0 (phase offset $\varepsilon^\varphi_\ell$)', 'Order 1 (timing jitter, $z_{\ell,1}$)'}, ...
    arrayfun(@(p) sprintf('Order %d ($z_{\\ell,%d}$)', p, p), orders_shown(3:end), 'UniformOutput', false)];

figure('Name', 'Shape comparison', 'Position', [100 100 1100 480]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; hold on;
for i = 1:numel(orders_shown)
    p = orders_shown(i);
    plot(nu_th(sel)*tau_CD, S_order_th(sel, p+1)/max(S_order_th(:, p+1)), 'Color', colors_order(i, :), 'LineWidth', 1.4);
end
set(gca, 'XScale', 'log', 'YScale', 'log');
xlim(x_plot); ylim([1e-7 2]); grid on;
xlabel('Frequency $\nu\,\tau_{\mathrm{CD}}$', tex{:}); ylabel('PSD / maximum');
legend(order_names, 'Location', 'southwest', tex{:});
title('Phase distortion of order $p$', tex{:});

nexttile; hold on;
for s = 1:4
    plot(nu_th(sel)*tau_CD, S_power_th(sel, s)/S_power_th(1, s), 'Color', colors_power(s, :), 'LineWidth', 1.6);
end
plot(nu_th(sel)*tau_CD, S_order_th(sel, 2)/S_order_th(1, 2), 'k--', 'LineWidth', 1.2);
plot(nu_th(sel)*tau_CD, S_order_th(sel, 1)/max(S_order_th(:, 1)), ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.4);
set(gca, 'XScale', 'log', 'YScale', 'log');
xlim(x_plot); ylim([1e-7 2]); grid on;
xlabel('Frequency $\nu\,\tau_{\mathrm{CD}}$', tex{:}); ylabel('PSD / maximum');
legend([cellfun(@(c) ['Power, ' c], scheme_label, 'UniformOutput', false), ...
    {'Timing jitter (order 1)', 'Phase offset (order 0)'}], 'Location', 'southwest');
title('Instantaneous EEPN power $\sigma^2_{\mathrm{EEPN},\ell}$', tex{:});
sgtitle(sprintf('%s: $N_{\\mathrm{CD}} = %d$, $1/\\tau_{\\mathrm{CD}} = %.1f$ MHz (theory, exact discrete)', ...
    system_name, N_CD, 1e-6/tau_CD), tex{:});

%% Figure 2: order-p phase distortions, simulation vs theory
sel1 = nu1*tau_CD >= 0.05 & nu1*tau_CD <= x_plot(2);
figure('Name', 'Order-p phase distortion PSD', 'Position', [120 120 1100 620]);
tiledlayout(2, ceil(numel(orders_shown)/2), 'TileSpacing', 'compact');
for i = 1:numel(orders_shown)
    p = orders_shown(i);
    nexttile; hold on;
    plot(nu1(sel1)*1e-6, S_order_sim(sel1, i), 'Color', colors_order(i, :), 'LineWidth', 1);
    plot(nu_th(sel)*1e-6, S_order_th(sel, p+1), 'k--', 'LineWidth', 1);
    set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
    xlim(x_plot/tau_CD*1e-6);
    ylim([1e-6 3]*max(S_order_th(:, p+1)));
    xlabel('Frequency $\nu$ (MHz)', tex{:}); ylabel('PSD (rad$^2$/Hz)', tex{:});
    title(order_names{i}, tex{:});
    if i == 1
        legend({'Simulation', 'Theory'}, 'Location', 'southwest');
    end
end
sgtitle('Phase distortion of order $p$ (LO phase only)', tex{:});

%% Figure 3: error power, simulation vs theory
sel2 = nu2*tau_CD >= 0.05 & nu2*tau_CD <= x_plot(2);
figure('Name', 'Error power PSD', 'Position', [140 80 1100 760]);
tiledlayout(2, 2, 'TileSpacing', 'compact');
for s = 1:4
    nexttile; hold on;
    plot(nu2(sel2)*1e-6, S_err_power(sel2, s), 'Color', [0.85 0.33 0.10], 'LineWidth', 1);
    plot(nu2(sel2)*1e-6, S_path_power(sel2, s), 'Color', [0 0.45 0.74], 'LineWidth', 1);
    plot(nu1(sel1)*1e-6, S_power_sim(sel1, s), 'Color', [0.47 0.67 0.19], 'LineWidth', 1);
    plot(nu_th(sel)*1e-6, S_power_th(sel, s), 'k--', 'LineWidth', 1.3);
    plot(nu_th(sel)*1e-6, S_power_th(sel, s) + floor_th(s), 'k:', 'LineWidth', 1.3);
    set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
    xlim(x_plot/tau_CD*1e-6);
    ylim([1e-4 3]*S_power_th(1, s));
    xlabel('Frequency $\nu$ (MHz)', tex{:}); ylabel('PSD (1/Hz)');
    title(scheme_label{s});
    if s == 1
        legend({'$|y_\ell - x_\ell|^2$, full chain', '$\sigma^2_{\mathrm{EEPN},\ell}$, same LO phase path', ...
            '$\sigma^2_{\mathrm{EEPN},\ell}$, long LO phase path', 'Theory', 'Theory + data-symbol floor'}, ...
            'Location', 'southwest', tex{:});
    end
end
sgtitle('PSD of the error power (genie-aided compensation)');

%% Figure 4: complex error over the signal band
figure('Name', 'Complex error spectrum', 'Position', [160 60 800 520]); hold on;
for s = 1:4
    plot(f_band*1e-9, S_err(:, s), 'Color', [colors_power(s, :) 0.6], 'LineWidth', 1);
end
for s = 1:4
    plot(f_band*1e-9, S_err_th(:, s), '--', 'Color', 0.6*colors_power(s, :), 'LineWidth', 1.4);
end
set(gca, 'YScale', 'log'); grid on;
xlim([-0.5 0.5]*R_sym*1e-9);
xlabel('Frequency $\nu = f$ (GHz)', tex{:}); ylabel('PSD of $y_\ell - x_\ell$ (1/Hz)', tex{:});
legend(scheme_label, 'Location', 'south');
title('Complex error over the signal band: simulation (solid), residual-phase variance profile (dashed)');

%% Local functions
function Q = orthonormal_polynomials(M, P)
%ORTHONORMAL_POLYNOMIALS psi_p(k), k = -M..M, p = 0..P, orthonormal under the
%unweighted sum, positive leading coefficient (QR of the Legendre polynomials,
%well conditioned unlike monomials; same basis as calculate_theoretical_akf.m).
    t = (-M:M).'/M;
    L = zeros(2*M+1, P+1);
    L(:, 1) = 1;
    if P >= 1
        L(:, 2) = t;
    end
    for r = 2:P
        L(:, r+1) = ((2*r-1)*t.*L(:, r) - (r-1)*L(:, r-1))/r;
    end
    [Q, ~] = qr(L, 0);
    Q = Q.*sign(sum(Q.*L, 1));
end

function b = increment_filter(psi, p, M)
%INCREMENT_FILTER Weights of a zero-sum window functional on the N increments
%of the window. Window weights w_k (k = -M..M) act on phi_{l+k}: for p >= 1
%z_{l,p} (w = psi_p/sqrt(N_CD)), for p = 0 the phase offset
%eps^phi_l = phi_l - mean_k phi_{l+k}. Since sum(w) = 0,
%sum_k w_k phi_{l+k} = -sum_j cumsum(w)_j * Delta_phi, so b = cumsum(w).
    N_CD = 2*M + 1;
    w = psi/sqrt(N_CD);
    if p == 0
        w = -ones(N_CD, 1)/N_CD;
        w(M+1) = w(M+1) + 1;
    end
    b = cumsum(w);
    assert(abs(b(end)) < 1e-10, 'Window weights must sum to zero.');
    b = b(1:end-1);
end

function c = autocorrelation(b, max_lag)
%AUTOCORRELATION sum_j b_j b_{j+d}, d = 0..max_lag (FFT, no wrap-around).
    nfft = 2^nextpow2(2*numel(b));
    B = fft(b, nfft);
    c = real(ifft(abs(B).^2));
    c = c(1:max_lag+1);
    c(numel(b)+1:end) = 0;
end

function [c, mu] = power_covariance(cfg, scheme, order, lag_step)
%POWER_COVARIANCE Exact covariance C(d), d = 0..N, of sigma2_EEPN for LO-PC,
%CPR or order-P compensation (calculate_theoretical_akf.m minus the squared
%mean). For P >= 2 the exact covariance is evaluated every lag_step lags and
%interpolated by a spline (C(d) is a polynomial in d on 0..N).
    N = cfg.CD_memory;
    switch scheme
        case 'LO'
            [akf, mu] = calculate_theoretical_akf(0:N, cfg, 'LO_phase_cancellation');
        case 'CPR'
            [akf, mu] = calculate_theoretical_akf(0:N, cfg, 'CPR');
        otherwise
            cfg.compensation_order = order;
            if order >= 2 && lag_step > 1
                lags = unique([0:lag_step:N, N]);
                [akf, mu] = calculate_theoretical_akf(lags, cfg, 'full_compensation');
                akf = interp1(lags, akf, 0:N, 'spline');
            else
                [akf, mu] = calculate_theoretical_akf(0:N, cfg, 'full_compensation');
            end
    end
    c = akf(:) - mu^2;
    c(end) = 0;                                % C(N) = 0 exactly (windows share no increment)
end

function r = residual_variance_profile(Qp)
%RESIDUAL_VARIANCE_PROFILE diag(Pi_perp K Pi_perp) with K_ij = min(i, j), i.e.
%E{(eps^{(P)}_{l,k})^2}/sigma_ph^2 for k = -M..M, where Pi_perp removes the
%polynomials in the columns of Qp. A common phase offset of the window
%cancels, so the Wiener process may start at the first sample.
    n = size(Qp, 1);
    i = (1:n).';
    KQ = cumsum(i.*Qp, 1) + i.*(sum(Qp, 1) - cumsum(Qp, 1));    % K*Qp in O(n)
    r = i - 2*sum(Qp.*KQ, 2) + sum((Qp*(Qp.'*KQ)).*Qp, 2);
end

function S = psd_from_acf(c, nfft, R_sym)
%PSD_FROM_ACF Two-sided PSD per Hz on nu = (0..nfft/2)*R_sym/nfft from a
%covariance c(d), d = 0..N, that vanishes beyond N (requires nfft > 2N).
    x = zeros(nfft, 1);
    n = numel(c);
    x(1:n) = c;
    x(end-n+2:end) = flipud(c(2:end));
    S = real(fft(x))/R_sym;
    S = S(1:nfft/2+1);
end

function S = psd_from_acf_at(c, nu, R_sym)
%PSD_FROM_ACF_AT Same as psd_from_acf, at arbitrary frequencies nu (Hz).
    d = (1:numel(c)-1);
    S = (c(1) + 2*cos(2*pi*nu(:)/R_sym*d)*c(2:end))/R_sym;
end

function rho = window_autocorrelation(w, max_lag)
%WINDOW_AUTOCORRELATION Normalized autocorrelation of the Welch window, lags
%0..max_lag: E{Welch}(nu) is the Fourier transform of C(d)*rho(d).
    nfft = 2^nextpow2(2*numel(w));
    r = real(ifft(abs(fft(w, nfft)).^2));
    rho = r(1:max_lag+1)/r(1);
end

function S = welch_psd(x, win, nfft, R_sym)
%WELCH_PSD Two-sided Welch PSD per Hz of the mean-removed sequence, nu >= 0.
    x = x(:) - mean(x);
    S = pwelch(x, win, floor(numel(win)/2), nfft, R_sym, 'twosided');
    S = S(1:nfft/2+1);
end

function S = psd_order_continuum(p, nu, tau_CD, sigma2_ph, R_sym)
%PSD_ORDER_CONTINUUM Large-N_CD form: |H_p|^2 times the LO phase PSD, with
%|H_0|^2 = (1 - j_0(alpha))^2 (phase offset) and |H_p|^2 = (2p+1) j_p(alpha)^2,
%alpha = pi*nu*tau_CD, j_p the spherical Bessel function.
    alpha = pi*nu*tau_CD;
    S_phi = sigma2_ph./(4*sin(pi*nu/R_sym).^2)/R_sym;
    jp = sqrt(pi./(2*alpha)).*besselj(p + 0.5, alpha);
    if p == 0
        S = (1 - jp).^2.*S_phi;
    else
        S = (2*p + 1)*jp.^2.*S_phi;
    end
end

function S = psd_power_closed_form(scheme, nu, tau_CD, sigma2_ph, N_CD, R_sym)
%PSD_POWER_CLOSED_FORM Large-N_CD closed forms of the power PSD,
%S(nu) = 4 sigma_ph^4 N_CD^3/R_sym * int_0^1 G(s) cos(omega s) ds with the
%covariance shape G(s) of Code/Derivations/akf_derivations.tex and
%omega = 2 pi nu tau_CD. Cancellation limits the accuracy for omega < ~0.05.
    w = 2*pi*nu*tau_CD;
    switch scheme
        case 'LO'
            % The leading 1/w^2 term (cusp of C at 0) with its discrete correction,
            % w -> 2 N_CD sin(pi nu/R_sym), keeps the formula accurate up to nu ~ R_sym/2.
            wd = 2*N_CD*sin(pi*nu/R_sym);
            I = 1./(12*wd.^2) - 2./w.^4 + sin(w/2)./(2*w.^3) + 2*sin(w)./w.^5;
        case 'CPR'
            I = 2./(3*w.^4) + 8./w.^6 + 2*sin(w)./w.^5 + 12*cos(w)./w.^6 - 20*sin(w)./w.^7;
    end
    S = 4*sigma2_ph^2*N_CD^3*I/R_sym;
end

function sh = shape_metrics(S, x)
%SHAPE_METRICS Type (low-pass: maximum at nu = 0), peak position, half-power
%band and power-law exponents of S(x), x = nu*tau_CD >= 0 (x(1) = 0).
    [S_max, i_max] = max(S);
    sh.peak = x(i_max);
    if i_max == 1
        sh.type = 'low-pass';
    else
        sh.type = 'band-pass';
    end
    lo = find(S(1:i_max) < S_max/2, 1, 'last');
    if isempty(lo)
        sh.f_lo = 0;
    else
        sh.f_lo = x(lo + 1);
    end
    hi = i_max - 1 + find(S(i_max:end) < S_max/2, 1, 'first');
    sh.f_hi = x(hi);
    band_mean = @(a, b) mean(S(x >= a & x < b));
    % Low end at x ~ 0.06: far below every peak, but above the round-off level
    % of the order-5 PSD, which starts as x^8
    sh.slope_low = log10(band_mean(0.072, 0.088)/band_mean(0.045, 0.055))/log10(1.6);
    sh.slope_high = log10(band_mean(60, 90)/band_mean(20, 30))/log10(3);
end
