%EXPORT_BLOCKLENGTH_COMPOUND_FOR_PAPER CCDF of the instantaneous EEPN error power |e_l|^2 as reference
%curve of the block-length figure (fig:block:ccdf), on the grid of export_blocklength_for_paper.m.
%
%   Simulation  full chain with genie-aided receivers and Maxwell-Boltzmann shaped 64QAM
%   Theory      compound distribution Pr{|e_l|^2 > z} = E{exp(-z/sigma2_EEPN,l)} from the derived
%               eigenvalues
%   PowerNorm = |e_l|^2 / E{sigma2_EEPN,l} of the same scheme, read from <scheme>_ccdf_simulation.csv.
%
%   Export: <scheme>_ccdf_error_power.csv (PowerNorm,CCDF_sim,CCDF_theory; simulation NaN below
%   min_hits exceedances) and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = eepn.io.export_folder('blocklength');
grid_dir = eepn.io.export_folder('blocklength');   % PowerNorm grid of export_blocklength_for_paper.m

schemes = {'LOPC', 'CPR', 'TR'};
entropy_bits = 5;                           % entropy of the shaped 64QAM per 2D symbol
min_hits = 20;                              % simulated CCDF only where at least this many samples exceed

cfg = system_config('Terrestrial');         % physical system, noise-free: isolates EEPN
cfg = paper_receiver_config(cfg);
cfg.mod_order = 64;
cfg.num_transmission_symbols = 1e6;
cfg = init_parameter(cfg);
% At least one filter block: the overlap-add filter leaves the first and last block half empty.
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);

num_schemes = numel(schemes);

%% Theory
power_norm = cell(1, num_schemes);
mean_theory = zeros(1, num_schemes);
ccdf_theory = cell(1, num_schemes);
for s = 1:num_schemes
    grid_table = readmatrix(fullfile(grid_dir, [schemes{s} '_ccdf_simulation.csv']), 'NumHeaderLines', 1);
    power_norm{s} = grid_table(:, 2);
    lambda = eepn.theory.derived_eigenvalues(cfg, schemes{s});
    mean_theory(s) = calculate_theoretical_moments(lambda, cfg);
    ccdf_theory{s} = eepn.dist.compound_error_power_ccdf(power_norm{s}, lambda, mean_theory(s), cfg);
end

%% Simulation
rng(11);
cfg.Tx_symbols = eepn.sim.shaped_qam_symbols(cfg.mod_order, entropy_bits, cfg.num_transmission_symbols);
error_power = eepn.sim.instantaneous_error_power(cfg, schemes, 'genie');
ccdf_simulation = cell(1, num_schemes);
for s = 1:num_schemes
    counts = eepn.stats.count_exceedances(error_power{s}/mean_theory(s), power_norm{s});
    ccdf_simulation{s} = counts/numel(error_power{s});
    ccdf_simulation{s}(counts < min_hits) = NaN;
end
fprintf('Mean instantaneous EEPN error power / mean EEPN distortion power: %s\n', ...
    mat2str(cellfun(@mean, error_power)./mean_theory, 3));

%% Quick look (paper figure: Tex_Code/tikz/blocklength_ccdf_regimes.tex, curve |e_l|^2)
colors = lines(num_schemes);
figure; hold on;
scheme_lines = gobjects(1, num_schemes);
for s = 1:num_schemes
    scheme_lines(s) = plot(power_norm{s}, ccdf_simulation{s}, '-', 'Color', colors(s, :));
    plot(power_norm{s}, ccdf_theory{s}, ':', 'Color', colors(s, :));
end
set(gca, 'YScale', 'log'); grid on;
xlabel('Instantaneous EEPN error power / mean EEPN distortion power'); ylabel('CCDF');
title('solid: simulation (shaped 64QAM), dotted: compound theory');
legend(scheme_lines, schemes);

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    for s = 1:num_schemes
        file_name = [schemes{s} '_ccdf_error_power.csv'];
        eepn.io.write_csv(fullfile(out_dir, file_name), 'PowerNorm,CCDF_sim,CCDF_theory', ...
            [power_norm{s}, ccdf_simulation{s}, ccdf_theory{s}]);
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    parameters = struct('schemes', {schemes}, 'mode', 'genie', 'entropy_bits', entropy_bits, ...
        'min_hits', min_hits, 'seed', 'rng(11) before the shaped symbols', ...
        'grid', '<scheme>_ccdf_simulation.csv of export_blocklength_for_paper.m (column PowerNorm)');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
