%EXPORT_REALIZATION_THEORY_FOR_PAPER Theory curves for Sec. IX (realization of the EEPN
%compensation) of eepn_jlt_shared, prepared in the scratch copy eepn_jlt_scratch_realization.
%
%   Pure theory, no simulation (well below 1 min). Three data sets:
%
%   1) Tracking bandwidth of the timing recovery (Fig. fig:realization:tracking):
%      mean EEPN distortion power, normalized to 2*pi*dnu*tau_CD, of CPR plus timing recovery whose
%      estimate of b_{l,1} passes an ideal low-pass with cut-off nu_TR:
%         E/(2 pi dnu tau_CD) = 1/15 + 3/(2 pi) * int_{pi nu_TR tau_CD}^inf j_1(x)^2/x^2 dx,
%      i.e. genie-aided TR (eq:TGN:mean_order, P = 1) plus the untracked part of S_{b_1}
%      (eq:FDPE:component_psd), over nu_TR*tau_CD. Limits: 1/6 (CPR) and 1/15 (TR).
%
%   2) Mean EEPN distortion power over the compensation order (Fig. fig:realization:order):
%      (P+1)/(2(2P+1)(2P+3)) for P = 0..20 (eq:TGN:mean_order), normalized as above.
%
%   3) Block SNR with AWGN (Fig. fig:realization:block_snr): distribution of the block-averaged
%      error power (EEPN slow part + AWGN, eq:awgn:superposition) for CPR, TR (P = 1) and AF (P = 8),
%      Terrestrial preset, AWGN SNR 13.3 dB, B = 50000. EEPN part: generalized chi-square with the
%      coarse-grid eigenvalues (eq:downsample:rescaling), AWGN part: Gamma(B, sigma2/B); the PDF of
%      the sum by FFT inversion of the product of the characteristic functions (as in
%      export_satterthwaite_awgn_for_paper.m). Output over the block SNR -10 log10(power):
%      CDF = Pr{block SNR < x}. Also AWGN only (same AWGN power, no EEPN).
%
%   Writes (only if save_results; set env EEPN_REALIZATION_SAVE=1, target folder env
%   EEPN_REALIZATION_DIR, default Tex_Code/data/realization):
%     tracking_theory.csv     nuTRtauCD, Enorm
%     order_theory.csv        P, Enorm
%     block_snr_<case>.csv    SNRdB, CDF
%     block_snr_summary.csv   case, meanSNRdB, SNRdB_at_1e-3, SNRdB_at_1e-4
%     run_parameters.txt

clear; close all;
addpath('..'); addpath('../configs');

save_results = strcmp(getenv('EEPN_REALIZATION_SAVE'), '1');
data_dir = getenv('EEPN_REALIZATION_DIR');
if isempty(data_dir)
    data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Tex_Code', 'data', 'realization');
end

%% System
system_name = 'Terrestrial';
cfg = system_config(system_name);
cfg.oversampling_factor = 2;
cfg.compensation_order = 1;
cfg.num_transmission_symbols = 1;
cfg = init_parameter(cfg);
N = cfg.CD_memory;                          % paper: N (increments)
N_CD = N + 1;                               % paper: N_CD (phase samples)
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
snr_awgn_dB = 13.3;
sigma2_awgn = 10^(-snr_awgn_dB/10);
B = 50000;

%% 1) Tracking bandwidth (ideal low-pass on b_1)
jsph = @(p, x) sqrt(pi./(2*x)).*besselj(p + 0.5, x);
f1 = @(x) jsph(1, x).^2./x.^2;
I0 = integral(f1, 0, Inf, 'RelTol', 1e-10, 'AbsTol', 1e-14);
fprintf('check: int_0^inf j_1^2/x^2 dx = %.8f, pi/15 = %.8f\n', I0, pi/15);
nu_tau = logspace(-2, 2, 200).';
E_track = zeros(size(nu_tau));
for k = 1:numel(nu_tau)
    E_track(k) = 1/15 + 3/(2*pi)*integral(f1, pi*nu_tau(k), Inf, 'RelTol', 1e-10, 'AbsTol', 1e-14);
end
fprintf('tracking: E(nu tau = 0.01) = %.4f (1/6 = %.4f), E(nu tau = 100) = %.4f (1/15 = %.4f)\n', ...
    E_track(1), 1/6, E_track(end), 1/15);
half = 1/15 + 0.5*(1/6 - 1/15);
fprintf('tracking: half of the TR gain reached at nu_TR*tau_CD = %.3f\n', interp1(E_track, nu_tau, half));

%% 2) Order
P_list = (0:20).';
E_order = (P_list + 1)./(2*(2*P_list + 1).*(2*P_list + 3));

%% 3) Block SNR with AWGN
N_ds = 200;                                 % coarse grid: N' = 200 increments, N'_CD = 201 samples
n_ds = N_ds + 1;
K_ds = N_CD/n_ds;
B_ds = max(round(B/K_ds), 1);
cases = {'CPR', 0; 'TR', 1; 'AF4', 4; 'AF8', 8; 'AF16', 16};
n_fft = 2^16;
summary = zeros(size(cases, 1) + 1, 4);
curves = cell(size(cases, 1) + 1, 1);
tic;
w_case = cell(size(cases, 1), 1);
for c = 1:size(cases, 1)
    A_ds = build_A_order(cases{c, 2}, N_ds);
    w = sigma2_ph*K_ds*clean_eigs(eig(build_B_block(A_ds, N_ds, B_ds)));   % absolute power
    w_case{c} = w;
    E_theory = sigma2_ph*N_CD*(cases{c, 2} + 1)/(2*(2*cases{c, 2} + 1)*(2*cases{c, 2} + 3));
    [curves{c}, q, chk] = block_snr_curve(w, sigma2_awgn, B, n_fft);
    fprintf('%-4s mean EEPN = %.4e (closed form %.4e), mass = %.6f, mean err = %.2e\n', ...
        cases{c, 1}, sum(w), E_theory, chk(1), chk(2));
    summary(c, :) = [c, q];
end
% AWGN only
x = linspace(sigma2_awgn*(1 - 10/sqrt(B)), sigma2_awgn*(1 + 10/sqrt(B)), 4000).';
ccdf = gammainc(x/(sigma2_awgn/B), B, 'upper');
summary(end, :) = [0, snr_awgn_dB, -10*log10(interp_quantile(x, ccdf, 1e-3)), -10*log10(interp_quantile(x, ccdf, 1e-4))];
curves{end} = thin_curve(x, ccdf);
fprintf('block SNR: %.1f s\n', toc);
names = [cases(:, 1); {'AWGN'}];
fprintf('\n%-5s %10s %10s %10s\n', 'case', 'mean SNR', 'SNR@1e-3', 'SNR@1e-4');
for c = 1:numel(names)
    fprintf('%-5s %10.2f %10.2f %10.2f\n', names{c}, summary(c, 2), summary(c, 3), summary(c, 4));
end

%% 4) Realizations as genie-aided theory plus a white extra noise (P1, Sec. IX-D)
% If env EEPN_REALIZATION_SIM_SUMMARY points to the summary.csv of smoke_realization_block_snr.m
% (columns case,mode,num_blocks,mean_error_power,mean_SNRdB,theory_mean_error_power,excess_error_power),
% the measured mean excess of each realization over the genie-aided theory mean is added to the AWGN
% power, i.e., the estimation errors are modeled as additional white noise; output block_snr_<case>_<mode>_white.csv.
sim_summary = getenv('EEPN_REALIZATION_SIM_SUMMARY');
shifted = {};
if ~isempty(sim_summary)
    S = readtable(sim_summary, 'TextType', 'string', 'VariableNamingRule', 'preserve');
    for r = 1:height(S)
        case_r = S.("case")(r);
        c = find(strcmp(cases(:, 1), case_r));
        if isempty(c) || strcmp(S.mode(r), "genie"), continue; end
        sig2 = sigma2_awgn + S.excess_error_power(r);
        [cv, q] = block_snr_curve(w_case{c}, sig2, B, n_fft);
        shifted(end+1, :) = {sprintf('%s_%s', case_r, S.mode(r)), cv, q}; %#ok<SAGROW>
        fprintf('%-4s %-10s excess = %+.3e -> mean %.2f dB, 1e-3: %.2f dB\n', case_r, S.mode(r), ...
            S.excess_error_power(r), q(1), q(2));
    end
end

%% Export
if save_results
    if ~exist(data_dir, 'dir'), mkdir(data_dir); end
    local_write_csv(fullfile(data_dir, 'tracking_theory.csv'), 'nuTRtauCD,Enorm', [nu_tau, E_track]);
    local_write_csv(fullfile(data_dir, 'order_theory.csv'), 'P,Enorm', [P_list, E_order]);
    for c = 1:numel(names)
        local_write_csv(fullfile(data_dir, sprintf('block_snr_%s.csv', names{c})), 'SNRdB,CDF', curves{c});
    end
    local_write_csv(fullfile(data_dir, 'block_snr_summary.csv'), ...
        'case,meanSNRdB,SNRdB_1e-3,SNRdB_1e-4', summary);
    for r = 1:size(shifted, 1)
        local_write_csv(fullfile(data_dir, sprintf('block_snr_%s_white.csv', shifted{r, 1})), 'SNRdB,CDF', shifted{r, 2});
    end
    fid = fopen(fullfile(data_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'script = Code/experiments/export_realization_theory_for_paper.m\n');
    fprintf(fid, 'date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'system = %s, N_CD = %d, sigma2_ph = %.6e, AWGN SNR = %.1f dB, B = %d\n', ...
        system_name, N_CD, sigma2_ph, snr_awgn_dB, B);
    fprintf(fid, 'coarse grid: N_ds = %d, K = %.4f, B_ds = %d, n_fft = %d\n', N_ds, K_ds, B_ds, n_fft);
    fprintf(fid, 'block_snr_summary case: 1 CPR, 2 TR, 3 AF P=4, 4 AF P=8, 5 AF P=16, 0 AWGN only\n');
    fclose(fid);
    fprintf('Exported to %s\n', data_dir);
else
    fprintf('\nsave_results = false: nothing written (set EEPN_REALIZATION_SAVE=1 to export).\n');
end

%% Local functions
function [curve, q, chk] = block_snr_curve(w, sigma2_noise, B, n_fft)
%BLOCK_SNR_CURVE Block SNR distribution of sum_i w_i chi2_1 + sigma2_noise/(2B) chi2_2B (eq:awgn:superposition)
%by FFT inversion of the characteristic function. curve = [SNRdB, CDF]; q = [mean SNR, SNR at CDF 1e-3, 1e-4];
%chk = [mass, relative mean error].
    m = sum(w); v = 2*sum(w.^2);
    k1 = m + sigma2_noise; k2 = v + sigma2_noise^2/B; sd = sqrt(k2);
    x0 = max(0, k1 - 10*sd); x1 = k1 + 45*sqrt(v) + 10*sd;
    dx = (x1 - x0)/n_fft;
    x = x0 + (0:n_fft-1).'*dx;
    t = ((0:n_fft-1).' - n_fft/2)*(2*pi/(n_fft*dx));
    logcf = -B*log(1 - 1i*(sigma2_noise/B)*t);
    for i = 1:numel(w)
        logcf = logcf - 0.5*log(1 - 2i*w(i)*t);
    end
    pdf = cf_to_pdf(logcf, t, x0, dx);
    ccdf = pdf_to_ccdf(pdf, dx);            % Pr{power > x} = Pr{SNR < -10log10 x}
    chk = [sum(pdf)*dx, sum(x.*pdf)*dx/k1 - 1];
    q = [-10*log10(k1), -10*log10(interp_quantile(x, ccdf, 1e-3)), -10*log10(interp_quantile(x, ccdf, 1e-4))];
    curve = thin_curve(x, ccdf);
end

function A = build_A_order(P, N)
%BUILD_A_ORDER Gram matrix H'*H/(N+1) for the compensation of order P (P = 0: CPR) on a window
%with N increments, H = (I - Pi_P)*D with the least-squares projector onto polynomials of degree <= P.
    D = triu(ones(N+1, N));
    u = ((0:N).' - N/2)/(N + 1);
    [Q, ~] = qr(u.^(0:P), 0);
    H = D - Q*(Q.'*D);
    A = (H.'*H)/(N + 1);
end

function B = build_B_block(A, N, L)
    B = zeros(N+L-1);
    for r = 0:L-1
        B(r+1:r+N, r+1:r+N) = B(r+1:r+N, r+1:r+N) + A;
    end
    B = B/L;
end

function mu = clean_eigs(mu)
    mu = real(mu);
    mu(mu < 0) = 0;
end

function p = cf_to_pdf(logcf, t, x0, dx)
    n = numel(t);
    g = exp(logcf - 1i*t*x0);
    p = real((t(2) - t(1))/(2*pi)*((-1).^(0:n-1).').*fft(g));
    p = max(p, 0);
end

function c = pdf_to_ccdf(p, dx)
    c = flipud(cumsum(flipud(p)))*dx;
    c = min(c/c(1), 1);
end

function q = interp_quantile(x, ccdf, p)
    idx = find(ccdf >= p, 1, 'last');
    if isempty(idx) || idx >= numel(x)
        q = NaN; return;
    end
    q = interp1(ccdf(idx:idx+1), x(idx:idx+1), p);
end

function d = thin_curve(x, ccdf)
%THIN_CURVE Block SNR (dB) and CDF of the block SNR, CDF in [1e-8, 1 - 1e-6], about 600 points.
    keep = find(ccdf > 1e-8 & ccdf < 1 - 1e-6);
    keep = keep(unique(round(linspace(1, numel(keep), 600))));
    d = [-10*log10(x(keep)), ccdf(keep)];
    d = flipud(d);
end

function local_write_csv(path, header, data)
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', header);
    format = [repmat('%.10g,', 1, size(data, 2)-1), '%.10g\n'];
    fprintf(fid, format, data.');
    fclose(fid);
end
