%LONG_REALIZATION_BLOCK_SNR Block SNR of the realized EEPN compensation over many realizations (fig:realization:block_snr, markers).
%
%   Simulation  as smoke_realization_block_snr.m (same schemes, modes, B, AWGN and receiver settings), but over
%               independent chain realizations (seed seed_offset + r) until a deadline, to resolve the lower
%               tail of the CDF of the block SNR = -10*log10 of the block-averaged EEPN error power (with AWGN).
%               Batches of num_workers realizations run in parallel; after every batch the script saves a
%               checkpoint and rewrites all CSV files. It starts no batch that would end after the deadline and
%               resumes from the checkpoint in out_dir.
%   Export: checkpoint.mat, ecdf_<scheme>_<mode>.csv (SNRdB,CDF), block_snr_<scheme>_<mode>.csv (BlockSNRdB),
%   summary.csv and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = true;    % long run 2026-11-30: exports after every batch; set back to false afterwards

%% Parameters
run_profile = 'production';                 % 'smoke' (short check, export to tempdir) or 'production'
switch run_profile
    case 'smoke'
        num_symbols = 2e5;                  % per realization
        num_workers = 2;
        deadline = datetime('now') + minutes(3);
    case 'production'
        num_symbols = 20*50000 + 4*7308 + 1;   % exactly 20 blocks after the discarded 2*cfg.CD_memory symbols at each end
        num_workers = 4;
        deadline = datetime('2026-11-30 20:30:00');
end
out_dir = fullfile(eepn.io.export_folder('realization', run_profile), 'block_snr_long');

schemes = {'CPR', 'TR', 'AF4', 'AF8', 'AF16'};   % paper Tab. II; AF<P> = compensation of order P
modes = {'genie', 'data_aided', 'blind'};        % genie first: reference of the paired excess
B = 50000;                                  % block length in symbols
snr_dB = 13.3;
seed_offset = 1000;                         % realization r uses seed seed_offset + r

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

%% Simulation (batches until the deadline; resumes from the checkpoint)
if ~isfolder(out_dir), mkdir(out_dir); end
checkpoint_file = fullfile(out_dir, 'checkpoint.mat');
if isfile(checkpoint_file)
    load(checkpoint_file, 'state');
else
    state = struct('num_realizations', 0, 'seeds', [], ...
        'block_power', {repmat({zeros(0, 1)}, num_schemes, num_modes)}, ...
        'sum_error_power', zeros(num_schemes, num_modes), 'sum_paired_excess', zeros(num_schemes, num_modes), ...
        'num_samples', zeros(num_schemes, num_modes), 'batch_seconds', []);
end
fprintf('[%s] start: %d realizations in the checkpoint, deadline %s, out_dir %s\n', ...
    char(datetime('now')), state.num_realizations, char(deadline), out_dir);

if isempty(gcp('nocreate'))
    % The profile counts only the 2 performance cores of this laptop; the efficiency cores carry more workers.
    cluster = parcluster('Processes');
    cluster.NumWorkers = max(cluster.NumWorkers, num_workers);
    parpool(cluster, num_workers);
end
while true
    % The slowest batch so far (plus 10 %) decides whether the next one still ends before the deadline.
    expected_seconds = 1.1*max([0, state.batch_seconds]);
    if datetime('now') + seconds(expected_seconds) > deadline, break; end

    seeds = seed_offset + state.num_realizations + (1:num_workers);
    batch = cell(1, num_workers);
    batch_timer = tic;
    parfor k = 1:num_workers
        batch{k} = eepn.sim.realization_block_error_power(seeds(k), cfg, schemes, modes, B);
    end
    state.batch_seconds(end+1) = toc(batch_timer);
    for k = 1:num_workers
        state.block_power = cellfun(@(a, b) [a; b], state.block_power, batch{k}.block_power, 'UniformOutput', false);
        state.sum_error_power = state.sum_error_power + batch{k}.sum_error_power;
        state.sum_paired_excess = state.sum_paired_excess + batch{k}.sum_paired_excess;
        state.num_samples = state.num_samples + batch{k}.num_samples;
    end
    state.num_realizations = state.num_realizations + num_workers;
    state.seeds = [state.seeds, seeds];
    fprintf('[%s] batch in %.0f s: %d realizations, %d blocks per scheme and mode\n', char(datetime('now')), ...
        state.batch_seconds(end), state.num_realizations, numel(state.block_power{1, 1}));

    %% Export (after every batch, so the results survive any stop)
    if save_results
        % Save to a temporary file first, so an interrupted save never destroys the last checkpoint.
        save([checkpoint_file '.tmp.mat'], 'state', '-v7.3');
        movefile([checkpoint_file '.tmp.mat'], checkpoint_file, 'f');
        written_files = {'checkpoint.mat'};
        summary = table();
        for s = 1:num_schemes
            for m = 1:num_modes
                snr = -10*log10(state.block_power{s, m});
                sorted = sort(snr);
                n = numel(sorted);
                cdf = ((1:n).' - 0.5)/n;
                ecdf_file = sprintf('ecdf_%s_%s.csv', schemes{s}, modes{m});
                block_file = sprintf('block_snr_%s_%s.csv', schemes{s}, modes{m});
                eepn.io.write_csv(fullfile(out_dir, ecdf_file), 'SNRdB,CDF', [sorted, cdf]);
                eepn.io.write_csv(fullfile(out_dir, block_file), 'BlockSNRdB', snr);
                written_files = [written_files, {ecdf_file, block_file}]; %#ok<AGROW>
                mean_error_power = state.sum_error_power(s, m)/state.num_samples(s, m);
                summary = [summary; table(string(schemes{s}), string(modes{m}), n, mean_error_power, ...
                    -10*log10(mean(state.block_power{s, m})), mean_theory(s), mean_error_power - mean_theory(s), ...
                    state.sum_paired_excess(s, m)/state.num_samples(s, m), ...
                    interp1(cdf, sorted, 0.05, 'linear', sorted(1)), median(sorted), ...
                    'VariableNames', {'case', 'mode', 'num_blocks', 'mean_error_power', 'mean_SNRdB', ...
                    'theory_mean_error_power', 'excess_error_power', 'paired_excess_over_genie', ...
                    'SNR_q05_dB', 'SNR_q50_dB'})]; %#ok<AGROW>
            end
        end
        writetable(summary, fullfile(out_dir, 'summary.csv'));
        written_files{end+1} = 'summary.csv';
        parameters = struct('run_profile', run_profile, 'schemes', {schemes}, 'modes', {modes}, ...
            'num_symbols_per_realization', num_symbols, 'num_realizations', state.num_realizations, ...
            'seeds', state.seeds, 'B', B, 'snr_dB', snr_dB, 'deadline', char(deadline), ...
            'error_power', 'instantaneous |y_l - x_l|^2 (EEPN and AWGN), block-averaged over B');
        eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
    end
end
fprintf('[%s] stop: %d realizations\n', char(datetime('now')), state.num_realizations);
for s = 1:num_schemes
    fprintf('%-4s mean SNR (genie, data-aided, blind): %s dB, theory %.2f dB\n', schemes{s}, ...
        mat2str(-10*log10(state.sum_error_power(s, :)./state.num_samples(s, :)), 4), -10*log10(mean_theory(s)));
end
