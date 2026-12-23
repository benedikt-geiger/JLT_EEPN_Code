%COMPARE_COMPENSATION_SCHEMES_DEEP_TAIL CCDF of the EEPN distortion power sigma2_EEPN,l for the
%compensation schemes of paper Tab. II (fig:instantaneous:ccdf).
%
%   Each scheme in schemes is simulated in each receiver mode in modes (LO-PC only genie-aided).
%   Simulation  full signal chain; the EEPN distortion power is estimated by the moving variance
%               of the EEPN-induced error over cfg.block_length_SNR_evaluation symbols, which
%               averages out the data-induced fluctuation of the instantaneous EEPN error power
%   Model       EEPN distortion power of the TGN model from the same LO phase;
%               model_block: its moving average over the same block as the simulation
%   Theory      saddlepoint CCDF of the generalized chi-square (no sampling noise)
%   The CCDFs are pooled over M independent replications on a threshold grid fixed by the theory;
%   the band is a bootstrap over the replications.
%
%   Export to eepn_jlt_shared/data/ccdf_distortion_power: <case>_<kind>.csv (Power,CCDF,CCDF_lo,CCDF_hi)
%   with kind model, model_block, simulation (genie-aided) or <mode>; <case>_theory.csv (Power,CCDF);
%   run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 15 s) | 'timing' | 'production' (about 30 min)
switch run_profile
    case 'smoke'
        M = 4; N_sim = 4e5; num_workers = 0;
    case 'timing'                           % production length, 2 replications: timing and memory check
        M = 2; N_sim = 2e6; num_workers = 0;
    case 'production'
        M = 200; N_sim = 1e6; num_workers = 2;   % 2 = worker limit of the local cluster profile
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('ccdf_distortion_power', run_profile);   % eepn_jlt_shared/data only for 'production'

schemes = {'LOPC', 'CPR', 'TR', 'AF8'};     % paper Tab. II; AF<P> = compensation of order P
file_prefixes = {'LOPC', 'CPR', 'TR', 'AF'};   % as read by the TikZ file
modes = {'genie', 'blind'};                 % receiver realization: 'genie' | 'data_aided' | 'blind'
linewidth_Tx_over_LO = 0;                   % transmitter linewidth Delta nu_Tx relative to the LO linewidth (0: none)

cfg = system_config('Terrestrial');         % physical system, noise-free: isolates EEPN
cfg = paper_receiver_config(cfg);           % pulse shaping and receiver filters of all paper figures
cfg = realization_receiver_config(cfg);     % estimators of the data-aided and blind receivers
cfg.linewidth_Tx = linewidth_Tx_over_LO*cfg.linewidth;
cfg.mod_order = 16;
cfg.num_transmission_symbols = N_sim;
cfg.block_length_SNR_evaluation = 1000;     % window of the moving variance of the EEPN-induced error
cfg = init_parameter(cfg);
% At least one filter block: the overlap-add filter leaves the first and last block half empty.
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);

% Curves per scheme: the two model curves, then one simulation per mode. File names as read by the
% paper figure: <case>_simulation.csv (genie-aided), <case>_<mode>.csv (other modes).
kind_names = [{'model', 'model_block'}, modes];
kind_names(strcmp(kind_names, 'genie')) = {'simulation'};
num_schemes = numel(schemes);
num_kinds = numel(kind_names);

num_grid_points = 500;
target_ccdf_depth = 1e-9;                   % the grid ends where the theoretical CCDF reaches this value
grid_start_fraction = 0.02;                 % the grid starts at this fraction of the mean
num_bootstrap = 1000;
min_hit_runs = min(10, M);                  % keep grid points with exceedances in at least this many replications

%% Theory (one threshold grid and theory curve per scheme; independent of the receiver mode)
thresholds = zeros(num_grid_points, num_schemes);
ccdf_theory = zeros(num_grid_points, num_schemes);
mean_theory = zeros(1, num_schemes);
for s = 1:num_schemes
    lambda = eepn.theory.derived_eigenvalues(cfg, schemes{s});
    [thresholds(:, s), ccdf_theory(:, s), mean_theory(s)] = eepn.dist.saddlepoint_ccdf_grid( ...
        lambda, cfg, num_grid_points, target_ccdf_depth, grid_start_fraction);
end

%% Simulation
replications = eepn.sim.run_replications( ...
    @(seed) eepn.sim.distortion_power_statistics(cfg, schemes, modes, seed, thresholds), M, num_workers);
mean_mc = squeeze(sum(replications.sum, 1)./sum(replications.n, 1));   % scheme x kind

curves = cell(num_schemes, num_kinds);      % stays empty for LO-PC in modes other than genie
for s = 1:num_schemes
    for k = 1:num_kinds
        if isnan(replications.n(1, s, k)), continue; end
        curves{s, k} = eepn.stats.pooled_ccdf(replications.counts(:, :, s, k), replications.n(:, s, k), ...
                                              num_bootstrap, min_hit_runs);
    end
end
for s = 1:num_schemes
    fprintf('%-4s mean EEPN distortion power: theory %.3e, model %.3e', schemes{s}, mean_theory(s), mean_mc(s, 1));
    for k = 3:num_kinds
        fprintf(', %s %.3e', kind_names{k}, mean_mc(s, k));
    end
    fprintf('\n');
end

%% Quick look (paper figure: tikz/ccdf_distortion_power.tex in eepn_jlt_shared)
colors = lines(num_schemes);
figure; hold on;
scheme_lines = gobjects(1, num_schemes);
for s = 1:num_schemes
    scheme_lines(s) = plot(thresholds(:, s), ccdf_theory(:, s), ':', 'Color', colors(s, :));
    model = curves{s, 1};
    plot(thresholds(model.reliable, s), model.ccdf(model.reliable), '--', 'Color', colors(s, :), 'LineWidth', 0.5);
    for k = 3:num_kinds
        if isempty(curves{s, k}), continue; end
        simulation = curves{s, k};
        mode_style = containers.Map({'genie', 'data_aided', 'blind'}, {'-', '-.', '--'});
        plot(thresholds(simulation.reliable, s), simulation.ccdf(simulation.reliable), mode_style(modes{k - 2}), ...
            'Color', colors(s, :), 'LineWidth', 1.5);
    end
end
set(gca, 'YScale', 'log'); grid on;
xlabel('EEPN distortion power'); ylabel('CCDF');
title('thick: simulation (solid genie, dash-dot data-aided, dashed blind), thin dashed: model, dotted: theory');
legend(scheme_lines, schemes);

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    for s = 1:num_schemes
        for k = 1:num_kinds
            if isempty(curves{s, k}), continue; end
            curve = curves{s, k};
            keep = curve.reliable;
            file_name = sprintf('%s_%s.csv', file_prefixes{s}, kind_names{k});
            eepn.io.write_csv(fullfile(out_dir, file_name), 'Power,CCDF,CCDF_lo,CCDF_hi', ...
                [thresholds(keep, s), curve.ccdf(keep), curve.ccdf_lo(keep), curve.ccdf_hi(keep)]);
            written_files{end+1} = file_name; %#ok<SAGROW>
        end
        keep = isfinite(ccdf_theory(:, s)) & ccdf_theory(:, s) > 0;
        file_name = sprintf('%s_theory.csv', file_prefixes{s});
        eepn.io.write_csv(fullfile(out_dir, file_name), 'Power,CCDF', [thresholds(keep, s), ccdf_theory(keep, s)]);
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    parameters = struct('run_profile', run_profile, 'replications_M', M, 'symbols_per_replication', N_sim, ...
        'seeds', 'rng(r) for replication r', 'num_workers', num_workers, ...
        'schemes', {schemes}, 'modes', {modes}, 'kinds', {kind_names}, ...
        'num_grid_points', num_grid_points, 'target_ccdf_depth', target_ccdf_depth, ...
        'grid_start_fraction', grid_start_fraction, 'num_bootstrap', num_bootstrap, 'min_hit_runs', min_hit_runs);
    summary = struct('mean_theory', mean_theory, 'mean_per_scheme_and_kind', mean_mc);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files, summary);
end
