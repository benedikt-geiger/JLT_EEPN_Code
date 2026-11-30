%SMOKE_REALIZATION_BLOCK_SNR Block SNR of the realized EEPN compensation (fig:realization:block_snr, markers).
%
%   Simulation  for each scheme one chain realization (Terrestrial with AWGN), compensated in each
%               receiver mode (genie-aided, data-aided, blind; eepn.rx.compensate); block SNR
%               = -10*log10 of the block-averaged EEPN error power (with AWGN) over B symbols
%   Theory      mean error power = sigma2_AWGN + mean EEPN distortion power of order P (genie)
%
%   Export: ecdf_<scheme>_<mode>.csv (SNRdB,CDF), block_snr_<scheme>_<mode>.csv (BlockSNRdB),
%   summary.csv (read by export_realization_theory_for_paper.m) and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = fullfile(eepn.io.export_folder('realization'), 'block_snr_simulation');

schemes = {'CPR', 'TR', 'AF4', 'AF8', 'AF16'};   % paper Tab. II; AF<P> = compensation of order P
modes = {'genie', 'data_aided', 'blind'};
num_symbols = 1e6;                          % per scheme; at least a few blocks of B symbols
B = 50000;                                  % block length in symbols
snr_dB = 13.3;
seed = 1;                                   % every scheme sees the same chain realization

cfg = system_config('Terrestrial', 'UseSNR', true);
cfg.snr = snr_dB;
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % estimators of the data-aided and blind receivers
cfg.mod_order = 16;
cfg.num_transmission_symbols = num_symbols;
cfg.block_length_SNR_evaluation = 1;        % instantaneous |y_l - x_l|^2
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;
N_CD = cfg.CD_memory + 1;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
sigma2_awgn = 10^(-snr_dB/10);

num_schemes = numel(schemes);
num_modes = numel(modes);

%% Theory
orders = cellfun(@eepn.theory.compensation_order, schemes);
mean_theory = sigma2_awgn + sigma2_ph*N_CD*eepn.theory.normalized_mean_distortion_power(orders);

%% Simulation
block_power = cell(num_schemes, num_modes);     % block-averaged error power
mean_error_power = zeros(num_schemes, num_modes);
paired_excess = zeros(num_schemes, num_modes);   % mean error power minus that of the genie receiver, same realization
for s = 1:num_schemes
    rng(seed);
    [chain.Rx, chain.Tx, chain.Rx_phi, chain.Rx_up] = generate_received_symbols(cfg);
    for m = 1:num_modes
        compensated = eepn.rx.compensate(chain, cfg, schemes{s}, modes{m});
        error_power = estimate_moving_error_power(compensated(:), chain.Tx(:), cfg);
        if m == 1, error_power_genie = error_power; end
        block_power{s, m} = eepn.stats.block_average(error_power, B);
        mean_error_power(s, m) = mean(error_power);
        paired_excess(s, m) = mean(error_power - error_power_genie);
    end
end
for s = 1:num_schemes
    fprintf('%-4s mean SNR (genie, data-aided, blind): %s dB, theory %.2f dB\n', schemes{s}, ...
        mat2str(-10*log10(cellfun(@mean, block_power(s, :))), 4), -10*log10(mean_theory(s)));
end

%% Quick look (paper figure: tikz/realization_block_snr.tex, markers)
figure;
for s = 1:num_schemes
    subplot(1, num_schemes, s); hold on;
    for m = 1:num_modes
        sorted = sort(-10*log10(block_power{s, m}));
        plot(sorted, ((1:numel(sorted)) - 0.5)/numel(sorted), 'o-');
    end
    xline(-10*log10(mean_theory(s)), 'k:');
    grid on; xlabel('Block SNR (dB)'); ylabel('CDF'); title(schemes{s});
end
legend(modes, 'Interpreter', 'none', 'Location', 'northwest');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    summary = table();
    for s = 1:num_schemes
        for m = 1:num_modes
            snr = -10*log10(block_power{s, m});
            sorted = sort(snr);
            n = numel(sorted);
            cdf = ((1:n).' - 0.5)/n;
            ecdf_file = sprintf('ecdf_%s_%s.csv', schemes{s}, modes{m});
            block_file = sprintf('block_snr_%s_%s.csv', schemes{s}, modes{m});
            eepn.io.write_csv(fullfile(out_dir, ecdf_file), 'SNRdB,CDF', [sorted, cdf]);
            eepn.io.write_csv(fullfile(out_dir, block_file), 'BlockSNRdB', snr);
            written_files = [written_files, {ecdf_file, block_file}]; %#ok<AGROW>
            summary = [summary; table(string(schemes{s}), string(modes{m}), n, mean_error_power(s, m), ...
                -10*log10(mean(block_power{s, m})), mean_theory(s), mean_error_power(s, m) - mean_theory(s), ...
                paired_excess(s, m), interp1(cdf, sorted, 0.05, 'linear', sorted(1)), median(sorted), ...
                'VariableNames', {'case', 'mode', 'num_blocks', 'mean_error_power', 'mean_SNRdB', ...
                'theory_mean_error_power', 'excess_error_power', 'paired_excess_over_genie', 'SNR_q05_dB', 'SNR_q50_dB'})]; %#ok<AGROW>
        end
    end
    writetable(summary, fullfile(out_dir, 'summary.csv'));
    written_files{end+1} = 'summary.csv';
    parameters = struct('schemes', {schemes}, 'modes', {modes}, 'num_symbols', num_symbols, 'B', B, ...
        'snr_dB', snr_dB, 'seed', seed, 'error_power', 'instantaneous |y_l - x_l|^2 (EEPN and AWGN), block-averaged over B');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
