%EXPORT_SNR_LOSS_FOR_PAPER SNR loss due to EEPN and AWGN versus the block length (fig:block:snr_loss).
%Pure theory for the system of Tab. I.
%
%   SNR loss = gap between the AWGN-limited SNR 1/sigma2_AWGN and the block SNR at the CDF level cdf_level.
%   The block SNR is the inverse of the per-block average error power (EEPN and AWGN).
%     GenChi2  generalized chi-square distribution on the coarse grid, convolved with the AWGN part
%     Satt     Satterthwaite approximation of the EEPN part, convolved with the AWGN part
%     Mean     loss of the mean SNR, i.e., limit of long blocks
%     AWGN     AWGN only
%
%   Export: snr_loss_<case>_p3.csv (p3: CDF level 1e-3) and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = eepn.io.export_folder('snr_loss');

schemes = {'CPR', 'TR', 'AF8'};             % paper Tab. II; AF<P> = compensation of order P
N_coarse = [52 52 104];                     % coarse-grid increments N' per scheme; finer for the higher order
B_multipliers = 2.^(0:0.5:6);               % block length B in multiples of N_CD
cdf_level = 1e-3;                           % CDF of the block SNR at which the SNR loss is evaluated
n_fft = 2^15;                               % points of the FFT inversion

cfg = system_config('Terrestrial');
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 1;           % only sizes cfg in init_parameter
cfg = init_parameter(cfg);
N_CD = cfg.CD_memory + 1;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
noise_power = 10^(-cfg.snr_awgn/10);

%% Theory
snr_loss_tables = cell(1, numel(schemes));
for c = 1:numel(schemes)
    A_coarse = eepn.theory.gram_matrix(schemes{c}, N_coarse(c));
    K = N_CD/(N_coarse(c) + 1);             % spectral scale factor N_CD/N'_CD

    snr_loss_table = zeros(numel(B_multipliers), 6);
    for j = 1:numel(B_multipliers)
        B_coarse = round(B_multipliers(j)*(N_coarse(c) + 1));
        B = round(K*B_coarse);
        weights = sigma2_ph*eepn.theory.block_eigenvalues(A_coarse, K, B_coarse);
        mean_eepn_power = sum(weights);
        cmp = eepn.dist.satterthwaite_comparison(weights, noise_power/mean_eepn_power, B, n_fft);

        % The CDF of the block SNR equals the CCDF of the per-block average error power.
        power_gen_chi2 = eepn.dist.quantile_from_ccdf(cmp.x, cmp.ccdf_exact, cdf_level);
        power_satt = eepn.dist.quantile_from_ccdf(cmp.x, cmp.ccdf_satt_conv, cdf_level);
        power_awgn = noise_power*gammaincinv(cdf_level, B, 'upper')/B;
        error_powers = [power_gen_chi2, power_satt, noise_power + mean_eepn_power, power_awgn];
        snr_loss_table(j, :) = [B/N_CD, B, 10*log10(error_powers/noise_power)];
    end
    snr_loss_tables{c} = snr_loss_table;
end

%% Quick look
figure; hold on;
colors = lines(numel(schemes));
for c = 1:numel(schemes)
    snr_loss_table = snr_loss_tables{c};
    plot(snr_loss_table(:, 1), snr_loss_table(:, 3), '-', 'Color', colors(c, :), 'DisplayName', schemes{c});
    plot(snr_loss_table(:, 1), snr_loss_table(:, 4), '--', 'Color', colors(c, :), 'HandleVisibility', 'off');
    plot(snr_loss_table(:, 1), snr_loss_table(:, 5), ':', 'Color', colors(c, :), 'HandleVisibility', 'off');
end
plot(snr_loss_tables{1}(:, 1), snr_loss_tables{1}(:, 6), 'k-', 'DisplayName', 'AWGN only');
set(gca, 'XScale', 'log'); grid on; legend;
xlabel('Normalized block length B/N_{CD}'); ylabel('SNR loss (dB)');
title('Solid: generalized chi-square, dashed: Satterthwaite, dotted: mean SNR');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = cell(1, numel(schemes));
    for c = 1:numel(schemes)
        written_files{c} = sprintf('snr_loss_%s_p%d.csv', schemes{c}, round(-log10(cdf_level)));
        eepn.io.write_csv(fullfile(out_dir, written_files{c}), 'B_over_NCD,B,GenChi2,Satt,Mean,AWGN', ...
            snr_loss_tables{c});
    end
    parameters = struct('schemes', {schemes}, 'N_coarse', N_coarse, 'B_multipliers', B_multipliers, ...
        'cdf_level', cdf_level, 'n_fft', n_fft);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
