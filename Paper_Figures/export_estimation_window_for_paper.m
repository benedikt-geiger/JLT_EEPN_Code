%EXPORT_ESTIMATION_WINDOW_FOR_PAPER Mean EEPN distortion power (and SNR) of the blind compensation of order P
%over the estimation window (fig:mitigation:window), without AWGN and without transmitter phase noise.
%
%   Simulation  independent chain realizations (Terrestrial, 16-QAM, no AWGN), blind, for each estimation
%               window N_est: CPR (P = 0) and the compensation of order P = 1, 2, 4, 8 with the component
%               estimator of full_compensation.m ('AF<P>', also for P = 1); the window of the (blind) CPR stage is
%               N_est for all orders. The CPR curve has a lower variance, so it is averaged over more
%               realizations (seeds_CPR) than the orders P >= 1 (seeds). Mean instantaneous EEPN error power over
%               the realizations (no AWGN, so it estimates the mean EEPN distortion power), 95 % confidence interval
%   Theory      mean EEPN distortion power of LO-PC (reference) and of each order, sigma_ph^2 times the sum of
%               the derived eigenvalues (paper Tab. III, eq. TGN:mean_order)
%   All powers are normalized to the mean EEPN distortion power of LO-PC; SNR = -10*log10 of the absolute power.
%
%   Export: window_<scheme>.csv (Window,PowerNorm,PowerNormLo,PowerNormHi,SNRdB,SNRlodB,SNRhidB),
%   theory.csv (Scheme index,P,PowerNorm,SNRdB; P = -1 for LO-PC), run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 30 s) | 'production' (a few minutes)
switch run_profile
    case 'smoke'
        seeds = 201; seeds_CPR = 201; num_symbols = 2^17;
    case 'production'
        seeds = [801:806 901:924]; seeds_CPR = [seeds 1001:1090 2001:2120]; num_symbols = 2^18;
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('realization_estimation_window', run_profile);

schemes = {'CPR', 'AF1', 'AF2', 'AF4', 'AF8'};   % AF<P> = compensation of order P, one estimator for P >= 1
schemes_AF = schemes(2:end);
theory_schemes = [{'LOPC'}, schemes];
modes = {'blind'};
windows = [128 256 512 1024 2048 4096 8192];   % estimation window N_est in symbols

cfg = system_config('Terrestrial');         % no AWGN
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);
cfg.mod_order = 16;
cfg.num_transmission_symbols = num_symbols;
cfg.block_length_SNR_evaluation = 1;        % instantaneous |y_l - x_l|^2
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 32768;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;

%% Theory
mean_theory = sigma2_ph*cellfun(@(scheme) sum(eepn.theory.derived_eigenvalues(cfg, scheme)), theory_schemes);
mean_LOPC = mean_theory(1);
theory_orders = cellfun(@eepn.theory.compensation_order, theory_schemes);
theory_orders(isnan(theory_orders)) = -1;   % LO-PC

%% Simulation
error_power_CPR = zeros(1, numel(windows), numel(seeds_CPR));
error_power_AF = zeros(numel(schemes_AF), numel(windows), numel(seeds));
for w = 1:numel(windows)
    cfg.CPR_window_length = windows(w);          % the CPR stage of all orders uses the estimation window
    cfg.full_compensation_estimation_window = windows(w);
    for r = 1:numel(seeds_CPR)
        error_power_CPR(1, w, r) = eepn.sim.realization_mean_error_power(seeds_CPR(r), cfg, schemes(1), modes);
    end
    for r = 1:numel(seeds)
        error_power_AF(:, w, r) = eepn.sim.realization_mean_error_power(seeds(r), cfg, schemes_AF, modes);
    end
end
[snr_CPR, snr_low_CPR, snr_high_CPR] = eepn.stats.snr_confidence_interval(error_power_CPR, 3);
[snr_AF, snr_low_AF, snr_high_AF] = eepn.stats.snr_confidence_interval(error_power_AF, 3);
snr = [snr_CPR; snr_AF]; snr_low = [snr_low_CPR; snr_low_AF]; snr_high = [snr_high_CPR; snr_high_AF];
power_norm = 10.^(-snr/10)/mean_LOPC;
power_norm_low = 10.^(-snr_high/10)/mean_LOPC;    % lower power end = upper SNR end
power_norm_high = 10.^(-snr_low/10)/mean_LOPC;
disp(array2table(power_norm, 'RowNames', schemes, 'VariableNames', compose('N_est_%d', windows)));

%% Quick look (paper figure: tikz/realization_window.tex)
figure; hold on;
for s = 1:numel(schemes)
    h = errorbar(windows, power_norm(s, :), power_norm(s, :) - power_norm_low(s, :), ...
        power_norm_high(s, :) - power_norm(s, :), 'o-');
    yline(mean_theory(s+1)/mean_LOPC, ':', 'Color', h.Color);
end
yline(1, 'k--');
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
xlabel('Estimation window N_{est}'); ylabel('Mean EEPN distortion power / LO-PC');
legend(schemes, 'Location', 'northeast');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    for s = 1:numel(schemes)
        file_name = sprintf('window_%s.csv', schemes{s});
        eepn.io.write_csv(fullfile(out_dir, file_name), ...
            'Window,PowerNorm,PowerNormLo,PowerNormHi,SNRdB,SNRlodB,SNRhidB', ...
            [windows(:), power_norm(s, :).', power_norm_low(s, :).', power_norm_high(s, :).', ...
             snr(s, :).', snr_low(s, :).', snr_high(s, :).']);
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    eepn.io.write_csv(fullfile(out_dir, 'theory.csv'), 'P,PowerNorm,SNRdB', ...
        [theory_orders(:), mean_theory(:)/mean_LOPC, -10*log10(mean_theory(:))]);
    written_files{end+1} = 'theory.csv';
    parameters = struct('run_profile', run_profile, 'seeds', seeds, 'seeds_CPR', seeds_CPR, 'num_symbols', num_symbols, ...
        'schemes', {schemes}, 'modes', {modes}, 'windows', windows, 'mean_LOPC', mean_LOPC, ...
        'error_power', ['mean instantaneous EEPN error power |y_l - x_l|^2, no AWGN, normalized to the mean ' ...
        'EEPN distortion power of LO-PC; 95 % CI over realizations; CPR window = N_est for all orders']);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
