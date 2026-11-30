%EXPORT_REALIZATION_THEORY_FOR_PAPER Theory curves of paper Sec. IX (realization of the EEPN compensation).
%
%   Tracking   mean EEPN distortion power of timing recovery with an ideal low-pass at nu_TR,
%              over nu_TR*tau_CD (fig:realization:tracking; eepn.theory.tracking_mean_distortion_power)
%   Order      mean EEPN distortion power over the compensation order P (eq. TGN:mean_order)
%   Block SNR  distribution of the block SNR with AWGN for the schemes (fig:realization:block_snr):
%              coarse-grid eigenvalues of Abar(B) plus Gamma-distributed AWGN (eepn.dist.block_snr_curve),
%              and AWGN only; optionally with the measured excess power of the realized receivers
%              (summary.csv of smoke_realization_block_snr.m) added to the AWGN as white noise
%   Powers normalized by 2 pi Delta_nu tau_CD; block SNR = -10*log10(block-averaged power).
%
%   Export: tracking_theory.csv, order_theory.csv, block_snr_<scheme>.csv, block_snr_AWGN.csv,
%   block_snr_summary.csv, block_snr_<scheme>_<mode>_white.csv (with the summary) and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = eepn.io.export_folder('realization');
simulation_summary_file = '';               % summary.csv of smoke_realization_block_snr.m; '' = skip

schemes = {'CPR', 'TR', 'AF4', 'AF8', 'AF16'};   % paper Tab. II; AF<P> = compensation of order P
nu_TR_tau_CD = logspace(-2, 2, 200).';      % normalized cut-off frequencies of the tracking curve
orders = (0:20).';                          % orders of the order curve
snr_awgn_dB = 13.3;
B = 50000;                                  % block length in symbols
N_coarse = 200;                             % coarse grid: N' = 200 increments, N'_CD = 201 samples
n_fft = 2^16;                               % points of the FFT inversion

cfg = system_config('Terrestrial');
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 1;           % only sizes cfg in init_parameter
cfg = init_parameter(cfg);
N_CD = cfg.CD_memory + 1;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
sigma2_awgn = 10^(-snr_awgn_dB/10);
K = N_CD/(N_coarse + 1);                    % spectral scale factor N_CD/N'_CD
B_coarse = max(round(B/K), 1);

num_schemes = numel(schemes);

%% Theory
mean_tracking = eepn.theory.tracking_mean_distortion_power(nu_TR_tau_CD);
mean_order = eepn.theory.normalized_mean_distortion_power(orders);

weights = cell(1, num_schemes);              % eigenvalues of Abar(B) as absolute powers
snr_curves = cell(1, num_schemes + 1);
snr_summary = zeros(num_schemes + 1, 4);     % [case number (0: AWGN only), mean SNR, SNR at CDF 1e-3, 1e-4]
for s = 1:num_schemes
    A_coarse = eepn.theory.gram_matrix(schemes{s}, N_coarse);
    weights{s} = sigma2_ph*eepn.theory.block_eigenvalues(A_coarse, K, B_coarse);
    [snr_curves{s}, snr_dB] = eepn.dist.block_snr_curve(weights{s}, sigma2_awgn, B, n_fft);
    snr_summary(s, :) = [s, snr_dB];
end
[snr_curves{end}, snr_dB] = eepn.dist.block_snr_curve([], sigma2_awgn, B, n_fft);   % AWGN only
snr_summary(end, :) = [0, snr_dB];
curve_names = [schemes, {'AWGN'}];
fprintf('Mean block SNR (dB) %s: %s\n', strjoin(curve_names, ', '), mat2str(snr_summary(:, 2).', 4));

% Realized receivers: their measured excess error power over the genie-aided theory as additional white noise.
white_noise_curves = {};
if ~isempty(simulation_summary_file)
    measured = readtable(simulation_summary_file, 'TextType', 'string');
    for r = 1:height(measured)
        s = find(strcmp(schemes, measured.case(r)));
        if isempty(s) || measured.mode(r) == "genie", continue; end
        curve = eepn.dist.block_snr_curve(weights{s}, sigma2_awgn + measured.excess_error_power(r), B, n_fft);
        white_noise_curves(end+1, :) = {sprintf('%s_%s', measured.case(r), measured.mode(r)), curve}; %#ok<SAGROW>
    end
end

%% Quick look (paper figures: tikz/realization_tracking.tex, realization_order.tex, realization_block_snr.tex)
figure;
subplot(1, 3, 1);
semilogx(nu_TR_tau_CD, mean_tracking); grid on;
xlabel('\nu_{TR}\tau_{CD}'); ylabel('E\{\sigma^2_{EEPN}\} / (2\pi\Delta\nu\tau_{CD})');
subplot(1, 3, 2);
semilogy(orders, mean_order, 'o'); grid on;
xlabel('Compensation order P'); ylabel('E\{\sigma^2_{EEPN}\} / (2\pi\Delta\nu\tau_{CD})');
subplot(1, 3, 3); hold on;
for c = 1:numel(snr_curves)
    plot(snr_curves{c}(:, 1), snr_curves{c}(:, 2));
end
set(gca, 'YScale', 'log'); grid on;
xlabel('Block SNR (dB)'); ylabel('CDF'); legend(curve_names, 'Location', 'northwest');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    eepn.io.write_csv(fullfile(out_dir, 'tracking_theory.csv'), 'nuTRtauCD,Enorm', [nu_TR_tau_CD, mean_tracking]);
    eepn.io.write_csv(fullfile(out_dir, 'order_theory.csv'), 'P,Enorm', [orders, mean_order]);
    written_files = {'tracking_theory.csv', 'order_theory.csv', 'block_snr_summary.csv'};
    for c = 1:numel(curve_names)
        file_name = sprintf('block_snr_%s.csv', curve_names{c});
        eepn.io.write_csv(fullfile(out_dir, file_name), 'SNRdB,CDF', snr_curves{c});
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    eepn.io.write_csv(fullfile(out_dir, 'block_snr_summary.csv'), 'case,meanSNRdB,SNRdB_1e-3,SNRdB_1e-4', snr_summary);
    for r = 1:size(white_noise_curves, 1)
        file_name = sprintf('block_snr_%s_white.csv', white_noise_curves{r, 1});
        eepn.io.write_csv(fullfile(out_dir, file_name), 'SNRdB,CDF', white_noise_curves{r, 2});
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    parameters = struct('schemes', {schemes}, 'case_numbers_in_summary', 'index into schemes, 0 = AWGN only', ...
        'snr_awgn_dB', snr_awgn_dB, 'B', B, 'N_coarse', N_coarse, 'B_coarse', B_coarse, 'n_fft', n_fft, ...
        'simulation_summary_file', simulation_summary_file);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
