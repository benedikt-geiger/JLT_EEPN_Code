%EXPORT_BLOCK_ERROR_POWER_PDF_FOR_PAPER PDF of the per-block average error power after CPR (fig:block:awgn, simulation).
%
%   Simulation  full system, genie-aided receiver, CPR, disjoint blocks of B symbols:
%                 eepn  without AWGN: per-block average EEPN error power
%                 both  with AWGN: per-block average error power of EEPN and AWGN
%               Batches of num_workers realizations run in parallel; with save_results = true, an interrupted
%               run resumes from a checkpoint in tempdir.
%   Theory and the simulation of AWGN only: plot_awgn_combination_pdf.m (same export folder).
%   Absolute powers (unit symbol power). Empty histogram bins are exported with PDF = 0, such that the lines of
%   the figure end at the first empty bin.
%
%   Export: awgn_pdf_simulation_<kind>.csv (Power,PDF) for kind = eepn, both and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 1 min) | 'production' (about 2 h)
switch run_profile
    case 'smoke'
        num_realizations = 4;               % per kind, 20 blocks each
    case 'production'
        num_realizations = 6000;
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('awgn_pdf', run_profile);

B = 50000;                                  % block length in symbols
blocks_per_realization = 20;
snr_dB = 13.3;
kinds = {'eepn', 'both'};
seed_offsets = [10000, 1000];               % realization r uses seed seed_offsets(i) + r
num_workers = 4;
N_coarse = 52;                              % coarse grid N' (even) of the theoretical variance (bin width)

%% Simulation
if isempty(gcp('nocreate'))
    % The profile counts only the 2 performance cores of this laptop; the efficiency cores carry more workers.
    cluster = parcluster('Processes');
    cluster.NumWorkers = max(cluster.NumWorkers, num_workers);
    parpool(cluster, num_workers);
end
num_kinds = numel(kinds);
cfgs = cell(1, num_kinds);
block_power = cell(1, num_kinds);
for i = 1:num_kinds
    with_awgn = strcmp(kinds{i}, 'both');
    cfg = system_config('Terrestrial', 'UseSNR', with_awgn);
    if with_awgn, cfg.snr = snr_dB; end
    cfg = paper_receiver_config(cfg);
    cfg = realization_receiver_config(cfg);
    cfg.mod_order = 16;
    cfg.num_transmission_symbols = blocks_per_realization*B + 4*7308 + 1;   % exactly 20 blocks after the discarded symbols
    cfg.block_length_SNR_evaluation = 1;    % instantaneous |y_l - x_l|^2
    cfg = init_parameter(cfg);
    cfg.discard_symbols_analysis = 2*cfg.CD_memory;
    cfgs{i} = cfg;

    state = struct('cfg', cfg, 'num_realizations', 0, 'block_power', zeros(0, 1));
    checkpoint_file = fullfile(tempdir, sprintf('block_error_power_pdf_checkpoint_%s_%s.mat', run_profile, kinds{i}));
    if save_results && isfile(checkpoint_file)
        checkpoint = load(checkpoint_file, 'state');
        if ~isequaln(checkpoint.state.cfg, cfg)
            error('%s belongs to a run with other settings; delete it to start a new run.', checkpoint_file);
        end
        state = checkpoint.state;
    end
    while state.num_realizations < num_realizations
        seeds = seed_offsets(i) + (state.num_realizations+1:min(state.num_realizations + num_workers, num_realizations));
        batch = cell(1, numel(seeds));
        parfor k = 1:numel(seeds)
            realization = eepn.sim.realization_block_error_power(seeds(k), cfg, {'CPR'}, {'genie'}, B);
            batch{k} = realization.block_power{1};
        end
        state.block_power = [state.block_power; vertcat(batch{:})];
        state.num_realizations = state.num_realizations + numel(seeds);
        if save_results
            % Save to a temporary file first, so an interrupted save never destroys the last checkpoint.
            save([checkpoint_file '.tmp.mat'], 'state');
            movefile([checkpoint_file '.tmp.mat'], checkpoint_file, 'f');
        end
        fprintf('%s: realization %d/%d done\n', kinds{i}, state.num_realizations, num_realizations);
    end
    block_power{i} = state.block_power;
end

%% Histograms with bins of a third of the theoretical standard deviation
N_CD = cfg.CD_memory + 1;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
sigma2_awgn = 10^(-snr_dB/10);
K = N_CD/(N_coarse + 1);                    % spectral scale factor N_CD/N'_CD
w = sigma2_ph*eepn.theory.block_eigenvalues(eepn.theory.gram_matrix('CPR', N_coarse), K, max(1, round(B/K)));
mean_theory = [sum(w), sum(w) + sigma2_awgn];
std_theory = sqrt([2*sum(w.^2), 2*sum(w.^2) + sigma2_awgn^2/B]);
histogram_centers = cell(1, num_kinds);
histogram_values = cell(1, num_kinds);
for i = 1:num_kinds
    [histogram_centers{i}, histogram_values{i}] = eepn.stats.histogram_pdf(block_power{i}, std_theory(i)/3);
    fprintf('%s: %d blocks, simulation / theory: mean %.4f, standard deviation %.4f\n', kinds{i}, ...
        numel(block_power{i}), mean(block_power{i})/mean_theory(i), std(block_power{i})/std_theory(i));
end

%% Quick look (paper figure: tikz/block_awgn_pdf.tex)
figure; hold on;
for i = 1:num_kinds
    plot(histogram_centers{i}, histogram_values{i}, 'o-', 'MarkerSize', 3);
end
set(gca, 'YScale', 'log'); grid on;
xlabel('Per-block average error power'); ylabel('PDF');
legend({'EEPN only', 'AWGN and EEPN'}, 'Location', 'northwest');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = cell(1, num_kinds);
    for i = 1:num_kinds
        written_files{i} = ['awgn_pdf_simulation_' kinds{i} '.csv'];
        eepn.io.write_csv(fullfile(out_dir, written_files{i}), 'Power,PDF', [histogram_centers{i}(:), histogram_values{i}(:)]);
    end
    parameters = struct('run_profile', run_profile, 'scheme', 'CPR', 'mode', 'genie', 'kinds', {kinds}, ...
        'num_realizations', num_realizations, 'blocks_per_realization', blocks_per_realization, 'B', B, ...
        'seeds', sprintf('rng(offset + r, threefry) for realization r, offset %d (eepn), %d (both)', seed_offsets), ...
        'snr_dB_both', snr_dB, 'N_coarse', N_coarse);
    summary = struct('mean_simulation', cellfun(@mean, block_power), 'mean_theory', mean_theory, ...
        'std_simulation', cellfun(@std, block_power), 'std_theory', std_theory);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfgs{2}, written_files, summary);
    for i = 1:num_kinds
        delete(fullfile(tempdir, sprintf('block_error_power_pdf_checkpoint_%s_%s.mat', run_profile, kinds{i})));
    end
end
