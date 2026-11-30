%EXPORT_ERROR_POWER_CCDF_FOR_PAPER CCDF of the instantaneous EEPN error power |e_l|^2 for the
%compensation schemes of paper Tab. II (fig:instantaneous:error_power, tikz/ccdf_error_power.tex).
%
%   Theory      compound distribution Pr{|e_l|^2 > z} = E{exp(-z/sigma2_EEPN,l)} from the derived
%               eigenvalues, AWGN of the same mean power, and the CCDF of the EEPN distortion
%               power sigma2_EEPN,l itself (generalized chi-square)
%   Simulation  (only if run_simulation) full chain with genie-aided receivers, Maxwell-Boltzmann
%               shaped and uniform 64QAM
%   PowerNorm = |e_l|^2 / E{sigma2_EEPN,l} of LO-PC.
%
%   Export: <scheme>_theory.csv (PowerNorm,Compound,AWGN,GenChi2), <scheme>_simulation.csv
%   (PowerNorm,Shaped,Uniform; rows with CCDF 0 dropped) and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_simulation = false;                     % full-chain simulation (about 1 min); theory alone takes seconds
out_dir = eepn.io.export_folder('ccdf_error_power');

schemes = {'LOPC', 'CPR', 'TR', 'AF8'};     % paper Tab. II; AF<P> = compensation of order P
entropy_bits = 5;                           % entropy of the shaped 64QAM per 2D symbol
power_norm = logspace(-3, log10(30), 300);  % threshold grid in units of the mean of LO-PC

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
thresholds = power_norm*mean_theory(1);     % mean EEPN distortion power of LO-PC as unit
ccdf_compound = zeros(num_schemes, numel(thresholds));
ccdf_awgn = zeros(num_schemes, numel(thresholds));
ccdf_distortion_power = zeros(num_schemes, numel(thresholds));
for s = 1:num_schemes
    ccdf_compound(s, :) = eepn.dist.compound_error_power_ccdf(thresholds/mean_theory(s), lambda{s}, mean_theory(s), cfg);
    ccdf_awgn(s, :) = exp(-thresholds/mean_theory(s));
    ccdf_distortion_power(s, :) = arrayfun(@(t) eepn.dist.distortion_power_ccdf(t, lambda{s}, cfg), thresholds);
end
fprintf('Mean EEPN distortion power relative to LO-PC: %s\n', mat2str(mean_theory/mean_theory(1), 4));

%% Simulation
ccdf_shaped = nan(num_schemes, numel(thresholds));
ccdf_uniform = nan(num_schemes, numel(thresholds));
if run_simulation
    rng(11);
    cfg.Tx_symbols = eepn.sim.shaped_qam_symbols(cfg.mod_order, entropy_bits, cfg.num_transmission_symbols);
    error_power_shaped = eepn.sim.instantaneous_error_power(cfg, schemes, 'genie');
    cfg.Tx_symbols = [];                    % uniform 64QAM, new realization
    error_power_uniform = eepn.sim.instantaneous_error_power(cfg, schemes, 'genie');
    for s = 1:num_schemes
        ccdf_shaped(s, :) = eepn.stats.count_exceedances(error_power_shaped{s}, thresholds)/numel(error_power_shaped{s});
        ccdf_uniform(s, :) = eepn.stats.count_exceedances(error_power_uniform{s}, thresholds)/numel(error_power_uniform{s});
    end
end

%% Quick look (paper figure: tikz/ccdf_error_power.tex)
colors = lines(num_schemes);
figure; hold on;
scheme_lines = gobjects(1, num_schemes);
for s = 1:num_schemes
    scheme_lines(s) = plot(power_norm, ccdf_compound(s, :), '-', 'Color', colors(s, :));
    plot(power_norm, ccdf_awgn(s, :), ':', 'Color', colors(s, :));
    plot(power_norm, ccdf_shaped(s, :), 'o', 'Color', colors(s, :), 'MarkerSize', 3);
end
set(gca, 'XScale', 'log', 'YScale', 'log'); ylim([1e-6 1]); grid on;
xlabel('Instantaneous EEPN error power / mean EEPN distortion power of LO-PC'); ylabel('CCDF');
title('solid: compound theory, dotted: AWGN, markers: simulation (shaped)');
legend(scheme_lines, schemes);

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    for s = 1:num_schemes
        file_name = [schemes{s} '_theory.csv'];
        eepn.io.write_csv(fullfile(out_dir, file_name), 'PowerNorm,Compound,AWGN,GenChi2', ...
            [power_norm.', ccdf_compound(s, :).', ccdf_awgn(s, :).', ccdf_distortion_power(s, :).']);
        written_files{end+1} = file_name; %#ok<SAGROW>
        if run_simulation
            keep = ccdf_shaped(s, :) > 0 & ccdf_uniform(s, :) > 0;
            file_name = [schemes{s} '_simulation.csv'];
            eepn.io.write_csv(fullfile(out_dir, file_name), 'PowerNorm,Shaped,Uniform', ...
                [power_norm(keep).', ccdf_shaped(s, keep).', ccdf_uniform(s, keep).']);
            written_files{end+1} = file_name; %#ok<SAGROW>
        end
    end
    parameters = struct('schemes', {schemes}, 'mode', 'genie', 'run_simulation', run_simulation, ...
        'entropy_bits', entropy_bits, 'seed', 'rng(11) before the shaped symbols', ...
        'power_norm', 'logspace(-3, log10(30), 300) times the mean EEPN distortion power of LO-PC');
    summary = struct('mean_theory', mean_theory);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files, summary);
end
