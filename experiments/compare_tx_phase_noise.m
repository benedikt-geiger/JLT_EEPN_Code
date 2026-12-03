%COMPARE_TX_PHASE_NOISE Impact of the transmitter phase noise on the error power after EEPN compensation.
%
%   Question    Does transmitter phase noise (linewidth Delta nu_Tx, paper Sec. II) change the
%               instantaneous EEPN error power after compensation? It passes the fiber and the CDC
%               filter and thus should reach the symbols as a common phase without EEPN.
%   Simulation  Terrestrial with AWGN; for each linewidth Delta nu_Tx the same chain realization
%               (same seed: same symbols, AWGN and LO phase), compensated per scheme and receiver
%               mode (eepn.rx.compensate); error power |y_l - x_l|^2 (EEPN and AWGN), mean and
%               block-averaged over B symbols.
%   Theory      mean error power = sigma2_AWGN + mean EEPN distortion power of order P (genie)

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                               % 'smoke' (about 1-2 min) or 'production'
schemes = {'LOPC', 'CPR', 'TR', 'AF8'};     % paper Tab. II; AF<P> = compensation of order P
modes = {'genie', 'data_aided', 'blind'};   % LO-PC exists only genie-aided
B = 50000;                                  % block length in symbols
snr_dB = 13.3;
seed = 1;
switch run_profile
    case 'smoke',      num_symbols = 2e5;
    case 'production', num_symbols = 2e6;
end

cfg = system_config('Terrestrial', 'UseSNR', true);
cfg.snr = snr_dB;
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % estimators of the data-aided and blind receivers
cfg.mod_order = 16;
cfg.num_transmission_symbols = num_symbols;
cfg.block_length_SNR_evaluation = 1;        % instantaneous |y_l - x_l|^2
linewidths_Tx = [0, cfg.linewidth];         % Delta nu_Tx: none and equal to the LO linewidth
out_dir = fullfile(eepn.io.export_folder('tx_phase_noise'), run_profile);

num_schemes = numel(schemes);
num_modes = numel(modes);
num_linewidths = numel(linewidths_Tx);

%% Theory
cfg = init_parameter(cfg);
N_CD = cfg.CD_memory + 1;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
sigma2_awgn = 10^(-snr_dB/10);
orders = cellfun(@eepn.theory.compensation_order, schemes);
normalized_mean = eepn.theory.normalized_mean_distortion_power(orders);
normalized_mean(isnan(orders)) = 1/4;       % LO-PC: E{sigma2_EEPN,l} = sigma_ph^2 N_CD/4 for N_CD >> 1
mean_theory = sigma2_awgn + sigma2_ph*N_CD*normalized_mean;

%% Simulation
mean_error_power = nan(num_schemes, num_modes, num_linewidths);
block_power = cell(num_schemes, num_modes, num_linewidths);   % block-averaged error power
for k = 1:num_linewidths
    cfg.linewidth_Tx = linewidths_Tx(k);
    cfg = init_parameter(cfg);
    cfg.discard_symbols_analysis = 2*cfg.CD_memory;
    rng(seed);
    [chain.Rx, chain.Tx, chain.Rx_phi, chain.Rx_up, chain.Tx_phi] = generate_received_symbols(cfg);
    for s = 1:num_schemes
        for m = 1:num_modes
            if isnan(orders(s)) && ~strcmp(modes{m}, 'genie'), continue; end
            compensated = eepn.rx.compensate(chain, cfg, schemes{s}, modes{m});
            error_power = estimate_moving_error_power(compensated(:), chain.Tx(:), cfg);
            mean_error_power(s, m, k) = mean(error_power);
            block_power{s, m, k} = eepn.stats.block_average(error_power, B);
        end
    end
end
mean_snr_dB = -10*log10(mean_error_power);
for s = 1:num_schemes
    for m = 1:num_modes
        if isnan(mean_snr_dB(s, m, 1)), continue; end
        fprintf('%-4s %-10s mean SNR without / with Tx phase noise: %.3f / %.3f dB (theory %.3f dB)\n', ...
            schemes{s}, modes{m}, mean_snr_dB(s, m, 1), mean_snr_dB(s, m, 2), -10*log10(mean_theory(s)));
    end
end

%% Quick look
figure;
for s = 1:num_schemes
    subplot(1, num_schemes, s); hold on;
    for m = 1:num_modes
        for k = 1:num_linewidths
            if isempty(block_power{s, m, k}), continue; end
            sorted = sort(-10*log10(block_power{s, m, k}));
            plot(sorted, ((1:numel(sorted)) - 0.5)/numel(sorted), 'o-', ...
                'DisplayName', sprintf('%s, \\Delta\\nu_{Tx} = %g kHz', modes{m}, linewidths_Tx(k)/1e3));
        end
    end
    xline(-10*log10(mean_theory(s)), 'k:', 'HandleVisibility', 'off');
    grid on; xlabel('Block SNR (dB)'); ylabel('CDF'); title(schemes{s});
end
legend('Location', 'northwest', 'Interpreter', 'none');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    summary = table();
    for k = 1:num_linewidths
        for s = 1:num_schemes
            for m = 1:num_modes
                if isnan(mean_error_power(s, m, k)), continue; end
                summary = [summary; table(linewidths_Tx(k), string(schemes{s}), string(modes{m}), ...
                    mean_error_power(s, m, k), mean_snr_dB(s, m, k), mean_theory(s), ...
                    'VariableNames', {'linewidth_Tx_Hz', 'case', 'mode', 'mean_error_power', ...
                    'mean_SNRdB', 'theory_mean_error_power'})]; %#ok<AGROW>
            end
        end
    end
    writetable(summary, fullfile(out_dir, 'summary.csv'));
    parameters = struct('run_profile', run_profile, 'schemes', {schemes}, 'modes', {modes}, 'B', B, ...
        'snr_dB', snr_dB, 'seed', seed, 'num_symbols', num_symbols, 'linewidths_Tx', linewidths_Tx, ...
        'error_power', 'instantaneous |y_l - x_l|^2 (EEPN and AWGN)');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, {'summary.csv'});
end
