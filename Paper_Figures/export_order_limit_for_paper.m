%EXPORT_ORDER_LIMIT_FOR_PAPER SNR over the compensation order P of the genie-aided compensation and its
%realizations, with AWGN (fig:mitigation:order).
%
%   Simulation  independent chain realizations (Terrestrial, 16-QAM, AWGN); CPR (P = 0) and the compensation of
%               order P with the component estimator of full_compensation.m ('AF<P>', also for P = 1), estimation window N_est:
%               genie-aided, data-aided, blind with one, two and three iterations; SNR = -10*log10 of
%               the mean instantaneous EEPN error power (with AWGN), 95 % confidence interval over the realizations
%   Theory      SNR of the AWGN power plus the mean EEPN distortion power of order P (paper eq. TGN:mean_order)
%
%   Export: order_<receiver>.csv (P,SNRdB,SNRlodB,SNRhidB) for genie, data_aided, blind_1iteration,
%   blind_2iterations, blind_3iterations; theory.csv (P,SNRdB), run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 1 min) | 'production' (several hours)
switch run_profile
    case 'smoke'
        seeds = 201; num_symbols = 2^17;
    case 'production'
        seeds = 201:400; num_symbols = 2^18;
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('realization_order_limit', run_profile);

orders = [0 1 2 4 6 8 10 12 14 16];         % at most 2Q = 30 with Q = 15 correlation lags
% P = 0: CPR (no iterations); P >= 1: one estimator for all orders, AF<P> = order P
schemes = [{'CPR'}, compose('AF%d', orders(2:end))];
receivers = {'genie', 'data_aided', 'blind_1iteration', 'blind_2iterations', 'blind_3iterations'};
snr_dB = 13.3;

cfg = system_config('Terrestrial', 'UseSNR', true);
cfg.snr = snr_dB;
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % estimators of the data-aided and blind receivers (paper Tab. III)
cfg.mod_order = 16;
cfg.num_transmission_symbols = num_symbols;
cfg.block_length_SNR_evaluation = 1;        % instantaneous |y_l - x_l|^2
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 32768;
N_CD = cfg.CD_memory + 1;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
sigma2_awgn = 10^(-snr_dB/10);

%% Theory
snr_theory = -10*log10(sigma2_awgn + sigma2_ph*N_CD*eepn.theory.normalized_mean_distortion_power(orders));

%% Simulation
error_power = zeros(numel(schemes), numel(receivers), numel(seeds));
for r = 1:numel(seeds)
    error_power(:, 1:2, r) = eepn.sim.realization_mean_error_power(seeds(r), cfg, schemes, {'genie', 'data_aided'});
    for iterations = 1:3
        blind_cfg = cfg;
        blind_cfg.full_compensation_blind_feedback_rounds = iterations - 1;
        error_power(:, 2 + iterations, r) = eepn.sim.realization_mean_error_power(seeds(r), blind_cfg, schemes, {'blind'});
    end
end
[snr, snr_low, snr_high] = eepn.stats.snr_confidence_interval(error_power, 3);
disp(array2table([orders(:), snr, snr_theory(:)], 'VariableNames', [{'P'}, receivers, {'theory'}]));

%% Quick look (paper figure: tikz/realization_order.tex)
figure; hold on;
plot(orders, snr, 'o-');
plot(orders, snr_theory, 'k--');
grid on; xlabel('Compensation order P'); ylabel('SNR (dB)');
legend([receivers, {'theory'}], 'Interpreter', 'none', 'Location', 'southwest');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    for k = 1:numel(receivers)
        file_name = sprintf('order_%s.csv', receivers{k});
        eepn.io.write_csv(fullfile(out_dir, file_name), 'P,SNRdB,SNRlodB,SNRhidB', ...
            [orders(:), snr(:, k), snr_low(:, k), snr_high(:, k)]);
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    eepn.io.write_csv(fullfile(out_dir, 'theory.csv'), 'P,SNRdB', [orders(:), snr_theory(:)]);
    written_files{end+1} = 'theory.csv';
    parameters = struct('run_profile', run_profile, 'seeds', seeds, 'num_symbols', num_symbols, ...
        'orders', orders, 'receivers', {receivers}, 'snr_dB', snr_dB, ...
        'error_power', 'mean instantaneous EEPN error power |y_l - x_l|^2 with AWGN; 95 % CI over realizations');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
