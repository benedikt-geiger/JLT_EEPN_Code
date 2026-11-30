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
    A_ds = eepn.theory.gram_matrix('order', N_ds, cases{c, 2});
    w = sigma2_ph*K_ds*eepn.theory.drop_zero_eigenvalues(eig(eepn.theory.block_gram_matrix(A_ds, B_ds)));   % absolute power
    w_case{c} = w;
    E_theory = sigma2_ph*N_CD*(cases{c, 2} + 1)/(2*(2*cases{c, 2} + 1)*(2*cases{c, 2} + 3));
    [curves{c}, q, chk] = eepn.dist.block_snr_curve(w, sigma2_awgn, B, n_fft);
    fprintf('%-4s mean EEPN = %.4e (closed form %.4e), mass = %.6f, mean err = %.2e\n', ...
        cases{c, 1}, sum(w), E_theory, chk(1), chk(2));
    summary(c, :) = [c, q];
end
[curves{end}, q] = eepn.dist.block_snr_curve([], sigma2_awgn, B, n_fft);   % AWGN only
summary(end, :) = [0, q];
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
        [cv, q] = eepn.dist.block_snr_curve(w_case{c}, sig2, B, n_fft);
        shifted(end+1, :) = {sprintf('%s_%s', case_r, S.mode(r)), cv, q}; %#ok<SAGROW>
        fprintf('%-4s %-10s excess = %+.3e -> mean %.2f dB, 1e-3: %.2f dB\n', case_r, S.mode(r), ...
            S.excess_error_power(r), q(1), q(2));
    end
end

%% Export
if save_results
    if ~exist(data_dir, 'dir'), mkdir(data_dir); end
    eepn.io.write_csv(fullfile(data_dir, 'tracking_theory.csv'), 'nuTRtauCD,Enorm', [nu_tau, E_track]);
    eepn.io.write_csv(fullfile(data_dir, 'order_theory.csv'), 'P,Enorm', [P_list, E_order]);
    for c = 1:numel(names)
        eepn.io.write_csv(fullfile(data_dir, sprintf('block_snr_%s.csv', names{c})), 'SNRdB,CDF', curves{c});
    end
    eepn.io.write_csv(fullfile(data_dir, 'block_snr_summary.csv'), ...
        'case,meanSNRdB,SNRdB_1e-3,SNRdB_1e-4', summary);
    for r = 1:size(shifted, 1)
        eepn.io.write_csv(fullfile(data_dir, sprintf('block_snr_%s_white.csv', shifted{r, 1})), 'SNRdB,CDF', shifted{r, 2});
    end
    fid = fopen(fullfile(data_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'script = Code/Paper_Figures/export_realization_theory_for_paper.m\n');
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
