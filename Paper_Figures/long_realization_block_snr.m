%LONG_REALIZATION_BLOCK_SNR Block SNR of the realized EEPN compensation over many realizations (fig:realization:block_snr, markers).
%
%   Simulation  as smoke_realization_block_snr.m (same B, AWGN and receiver settings), but over independent chain
%               realizations (seed seed_offset + r), to resolve the lower tail of the CDF of the block SNR
%               = -10*log10 of the per-block average error power (EEPN and AWGN). The blind receiver
%               estimates and compensates blind_iterations times: 3 (paper Tab. III, with the genie-aided and
%               data-aided receivers) or 1 (blind receiver only). Batches of num_workers realizations run in
%               parallel; with save_results = true, an interrupted run resumes from a checkpoint in tempdir.
%   Export: ecdf_<scheme>_<mode>.csv (SNRdB,CDF), thin_<scheme>_<mode>.csv (Power,CDF; markers of the figure),
%   summary.csv and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
blind_iterations = 3;                       % 3 | 1; the figure needs one run with each
switch blind_iterations
    case 3
        schemes = {'CPR', 'TR', 'AF4', 'AF8'};      % paper Tab. II; AF<P> = compensation of order P
        modes = {'genie', 'data_aided', 'blind'};   % genie first: reference of the paired excess
        folder_name = 'block_snr_sim';
    case 1
        schemes = {'TR', 'AF8'};                    % CPR has no iterations
        modes = {'blind'};
        folder_name = 'block_snr_sim_1iteration';
    otherwise
        error('No receivers defined for %d blind iterations.', blind_iterations);
end
run_profile = 'smoke';                      % 'smoke' (about 1 min) | 'production' (about 1 h)
switch run_profile
    case 'smoke'
        num_symbols = 2e5;                  % per realization
        num_realizations = 2;
        num_workers = 2;
    case 'production'
        num_symbols = 20*50000 + 4*7308 + 1;   % exactly 20 blocks after the discarded 2*cfg.CD_memory symbols at each end
        num_realizations = 332;
        num_workers = 4;
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = fullfile(eepn.io.export_folder('realization', run_profile), folder_name);

B = 50000;                                  % block length in symbols
snr_dB = 13.3;
seed_offset = 1000;                         % realization r uses seed seed_offset + r
% Staggered markers: genie-aided and data-aided on every second CDF level, blind on the levels in between.
marker_levels = [0.9 0.7 0.5 0.3 0.2 0.1 0.05 0.02 0.01 0.005 0.002 0.001];
min_blocks = 3;                             % blocks below the lowest marker

cfg = system_config('Terrestrial', 'UseSNR', true);
cfg.snr = snr_dB;
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % estimators of the data-aided and blind receivers
cfg.full_compensation_blind_feedback_rounds = blind_iterations - 1;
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
state = struct('cfg', cfg, 'num_realizations', 0, 'block_power', {repmat({zeros(0, 1)}, num_schemes, num_modes)}, ...
    'sum_error_power', zeros(num_schemes, num_modes), 'sum_paired_excess', zeros(num_schemes, num_modes), ...
    'num_samples', zeros(num_schemes, num_modes));
checkpoint_file = fullfile(tempdir, sprintf('block_snr_checkpoint_%s_%diterations.mat', run_profile, blind_iterations));
if save_results && isfile(checkpoint_file)
    checkpoint = load(checkpoint_file, 'state');
    if ~isequaln(checkpoint.state.cfg, cfg)
        error('%s belongs to a run with other settings; delete it to start a new run.', checkpoint_file);
    end
    state = checkpoint.state;
end

if isempty(gcp('nocreate'))
    % The profile counts only the 2 performance cores of this laptop; the efficiency cores carry more workers.
    cluster = parcluster('Processes');
    cluster.NumWorkers = max(cluster.NumWorkers, num_workers);
    parpool(cluster, num_workers);
end
while state.num_realizations < num_realizations
    seeds = seed_offset + (state.num_realizations+1:min(state.num_realizations + num_workers, num_realizations));
    batch = cell(1, numel(seeds));
    parfor k = 1:numel(seeds)
        batch{k} = eepn.sim.realization_block_error_power(seeds(k), cfg, schemes, modes, B);
    end
    for k = 1:numel(seeds)
        state.block_power = cellfun(@(a, b) [a; b], state.block_power, batch{k}.block_power, 'UniformOutput', false);
        state.sum_error_power = state.sum_error_power + batch{k}.sum_error_power;
        state.sum_paired_excess = state.sum_paired_excess + batch{k}.sum_paired_excess;
        state.num_samples = state.num_samples + batch{k}.num_samples;
    end
    state.num_realizations = state.num_realizations + numel(seeds);
    if save_results
        % Save to a temporary file first, so an interrupted save never destroys the last checkpoint.
        save([checkpoint_file '.tmp.mat'], 'state', '-v7.3');
        movefile([checkpoint_file '.tmp.mat'], checkpoint_file, 'f');
    end
    fprintf('Realization %d/%d done\n', state.num_realizations, num_realizations);
end
mean_error_power = state.sum_error_power./state.num_samples;
for s = 1:num_schemes
    fprintf('%-4s mean SNR (%s): %s dB, theory %.2f dB\n', schemes{s}, strjoin(modes, ', '), ...
        mat2str(-10*log10(mean_error_power(s, :)), 4), -10*log10(mean_theory(s)));
end

%% Quick look (paper figure: tikz/realization_block_snr.tex, markers)
block_snr = cellfun(@(power) sort(-10*log10(power)), state.block_power, 'UniformOutput', false);
num_blocks = numel(block_snr{1, 1});
cdf = ((1:num_blocks).' - 0.5)/num_blocks;
figure;
for s = 1:num_schemes
    subplot(1, num_schemes, s); hold on;
    for m = 1:num_modes
        plot(block_snr{s, m}, cdf, '.-');
    end
    xline(-10*log10(mean_theory(s)), 'k:');
    set(gca, 'YScale', 'log'); grid on;
    title(schemes{s}); xlabel('Block SNR (dB)'); ylabel('CDF');
end
legend([modes, {'theory (mean)'}], 'Interpreter', 'none', 'Location', 'southeast');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    summary = table();
    for s = 1:num_schemes
        for m = 1:num_modes
            ecdf_file = sprintf('ecdf_%s_%s.csv', schemes{s}, modes{m});
            eepn.io.write_csv(fullfile(out_dir, ecdf_file), 'SNRdB,CDF', [block_snr{s, m}, cdf]);

            first_level = 1 + strcmp(modes{m}, 'blind');
            levels = marker_levels(first_level:2:end).';
            levels = levels(levels >= min_blocks/num_blocks);
            marker_snr = interp1(cdf, block_snr{s, m}, levels);
            thin_file = sprintf('thin_%s_%s.csv', schemes{s}, modes{m});
            eepn.io.write_csv(fullfile(out_dir, thin_file), 'Power,CDF', [10.^(-marker_snr/10), levels]);

            written_files = [written_files, {ecdf_file, thin_file}]; %#ok<AGROW>
            summary = [summary; table(string(schemes{s}), string(modes{m}), num_blocks, mean_error_power(s, m), ...
                -10*log10(mean(state.block_power{s, m})), mean_theory(s), mean_error_power(s, m) - mean_theory(s), ...
                state.sum_paired_excess(s, m)/state.num_samples(s, m), ...
                interp1(cdf, block_snr{s, m}, 0.05, 'linear', block_snr{s, m}(1)), median(block_snr{s, m}), ...
                'VariableNames', {'case', 'mode', 'num_blocks', 'mean_error_power', 'mean_SNRdB', ...
                'theory_mean_error_power', 'excess_error_power', 'paired_excess_over_genie', ...
                'SNR_q05_dB', 'SNR_q50_dB'})]; %#ok<AGROW>
        end
    end
    writetable(summary, fullfile(out_dir, 'summary.csv'));
    written_files{end+1} = 'summary.csv';
    parameters = struct('run_profile', run_profile, 'blind_iterations', blind_iterations, 'schemes', {schemes}, ...
        'modes', {modes}, 'num_symbols_per_realization', num_symbols, 'num_realizations', num_realizations, ...
        'seeds', sprintf('rng(%d + r, threefry) for realization r', seed_offset), 'B', B, 'snr_dB', snr_dB, ...
        'error_power', 'instantaneous |y_l - x_l|^2 (EEPN and AWGN), averaged over each block of B symbols');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
    delete(checkpoint_file);
end
