%COMPARE_ERROR_POWER_COMPOUND CCDF of the instantaneous EEPN error power |e_l|^2 on an absolute axis,
%shaped vs. uniform 64QAM (earlier PNG version of fig:instantaneous:error_power; the paper figure now
%comes from export_error_power_ccdf_for_paper.m).
%
%   Simulation  full chain with genie-aided receivers, Maxwell-Boltzmann shaped and uniform 64QAM
%   Theory      compound distribution Pr{|e_l|^2 > z} = E{exp(-z/sigma2_EEPN,l)} from the derived
%               eigenvalues, and AWGN with the same mean power (exponential)
%
%   Export: PNG of the figure and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = tempdir;
png_name = 'compare_error_power_compound.png';

schemes = {'LOPC', 'CPR', 'TR', 'AF10'};    % paper Tab. II; AF<P> = compensation of order P
entropy_bits = 5;                           % entropy of the shaped 64QAM per 2D symbol
thresholds = logspace(-5, 1, 400);          % instantaneous EEPN error power |e_l|^2

cfg = system_config('Terrestrial');         % physical system, noise-free: isolates EEPN
cfg = paper_receiver_config(cfg);
cfg.mod_order = 64;
cfg.num_transmission_symbols = 1e6;
cfg = init_parameter(cfg);
% At least one filter block: the overlap-add filter leaves the first and last block half empty.
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);

num_schemes = numel(schemes);

%% Theory
lambda = cellfun(@(scheme) eepn.theory.derived_eigenvalues(cfg, scheme), schemes, 'UniformOutput', false);
mean_theory = cellfun(@(eigenvalues) calculate_theoretical_moments(eigenvalues, cfg), lambda);
ccdf_compound = zeros(num_schemes, numel(thresholds));
ccdf_awgn = zeros(num_schemes, numel(thresholds));
for s = 1:num_schemes
    ccdf_compound(s, :) = eepn.dist.compound_error_power_ccdf(thresholds/mean_theory(s), lambda{s}, mean_theory(s), cfg);
    ccdf_awgn(s, :) = exp(-thresholds/mean_theory(s));
end

%% Simulation
rng(11);
cfg.Tx_symbols = eepn.sim.shaped_qam_symbols(cfg.mod_order, entropy_bits, cfg.num_transmission_symbols);
error_power_shaped = eepn.sim.instantaneous_error_power(cfg, schemes, 'genie');
cfg.Tx_symbols = [];                        % uniform 64QAM, new realization
error_power_uniform = eepn.sim.instantaneous_error_power(cfg, schemes, 'genie');
ccdf_shaped = zeros(num_schemes, numel(thresholds));
ccdf_uniform = zeros(num_schemes, numel(thresholds));
for s = 1:num_schemes
    ccdf_shaped(s, :) = eepn.stats.count_exceedances(error_power_shaped{s}, thresholds)/numel(error_power_shaped{s});
    ccdf_uniform(s, :) = eepn.stats.count_exceedances(error_power_uniform{s}, thresholds)/numel(error_power_uniform{s});
end
fprintf('Mean instantaneous EEPN error power / mean EEPN distortion power (shaped): %s\n', ...
    mat2str(cellfun(@mean, error_power_shaped)./mean_theory, 3));

%% Quick look (this figure is the exported PNG)
colors = lines(num_schemes);
figure_handle = figure; hold on;
scheme_lines = gobjects(1, num_schemes);
for s = 1:num_schemes
    scheme_lines(s) = plot(thresholds, ccdf_shaped(s, :), '-', 'Color', colors(s, :), 'LineWidth', 2);
    plot(thresholds, ccdf_uniform(s, :), '--', 'Color', colors(s, :));
    plot(thresholds, ccdf_compound(s, :), '-', 'Color', colors(s, :));
    plot(thresholds, ccdf_awgn(s, :), ':', 'Color', colors(s, :));
end
set(gca, 'XScale', 'log', 'YScale', 'log'); ylim([1e-5 1]); xlim([1e-4 3]); grid on;
xlabel('Instantaneous EEPN error power |e_l|^2'); ylabel('CCDF');
title('thick: shaped 64QAM, dashed: uniform 64QAM, thin: compound theory, dotted: AWGN');
legend(scheme_lines, schemes, 'Location', 'southwest');

%% Export
if save_results
    exportgraphics(figure_handle, fullfile(out_dir, png_name), 'Resolution', 150);
    parameters = struct('schemes', {schemes}, 'mode', 'genie', 'entropy_bits', entropy_bits, ...
        'seed', 'rng(11) before the shaped symbols', 'thresholds', 'logspace(-5, 1, 400)');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, {png_name});
end
