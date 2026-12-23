%EXPORT_ERROR_POWER_CCDF_FOR_PAPER CCDF of the instantaneous EEPN error power |e_l|^2 for the
%compensation schemes of paper Tab. II (fig:instantaneous:error_power, tikz/ccdf_error_power.tex).
%
%   Theory      compound distribution Pr{|e_l|^2 > z} = E{exp(-z/sigma2_EEPN,l)} from the derived
%               eigenvalues, AWGN of the same mean power, and the CCDF of the EEPN distortion
%               power sigma2_EEPN,l itself (generalized chi-square)
%   Simulation  independent chain realizations with genie-aided receivers (paper Tab. III),
%               Maxwell-Boltzmann shaped and uniform 64QAM, pooled over the realizations
%   PowerNorm = |e_l|^2 / E{sigma2_EEPN,l} of LO-PC.
%
%   Export: <case>_theory.csv (PowerNorm,Compound,AWGN,GenChi2), <case>_simulation.csv
%   (PowerNorm,Shaped,Uniform; rows with CCDF 0 dropped) and run_info_<script>.json;
%   <case> = LOPC, CPR, TR, AF (P = 8).

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 1 min) | 'production' (about 15 min)
switch run_profile
    case 'smoke'
        num_runs = 2;
    case 'production'
        num_runs = 200;
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('ccdf_error_power', run_profile);

schemes = {'LOPC', 'CPR', 'TR', 'AF8'};     % paper Tab. II; AF<P> = compensation of order P
file_prefixes = {'LOPC', 'CPR', 'TR', 'AF'};   % as read by the TikZ file
seed_offset = 12;                           % realization r uses seed seed_offset + r
entropy_bits = 5;                           % entropy of the shaped 64QAM per 2D symbol
power_norm = logspace(-3, log10(30), 300);  % threshold grid in units of the mean of LO-PC

cfg = system_config('Terrestrial');         % physical system, noise-free: isolates EEPN
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % receiver of paper Tab. III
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
ccdf_shaped = zeros(num_schemes, numel(thresholds));
ccdf_uniform = zeros(num_schemes, numel(thresholds));
for r = 1:num_runs
    rng(seed_offset + r, 'twister');
    cfg.Tx_symbols = eepn.sim.shaped_qam_symbols(cfg.mod_order, entropy_bits, cfg.num_transmission_symbols);
    error_power_shaped = eepn.sim.instantaneous_error_power(cfg, schemes, 'genie');
    rng(seed_offset + r, 'twister');
    cfg.Tx_symbols = [];                    % uniform 64QAM
    error_power_uniform = eepn.sim.instantaneous_error_power(cfg, schemes, 'genie');
    for s = 1:num_schemes
        % All runs have the same number of symbols, so the mean over the runs is the pooled CCDF.
        num_samples = num_runs*numel(error_power_shaped{s});
        ccdf_shaped(s, :) = ccdf_shaped(s, :) + eepn.stats.count_exceedances(error_power_shaped{s}, thresholds).'/num_samples;
        ccdf_uniform(s, :) = ccdf_uniform(s, :) + eepn.stats.count_exceedances(error_power_uniform{s}, thresholds).'/num_samples;
    end
    fprintf('Realization %d/%d done\n', r, num_runs);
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
        file_name = [file_prefixes{s} '_theory.csv'];
        eepn.io.write_csv(fullfile(out_dir, file_name), 'PowerNorm,Compound,AWGN,GenChi2', ...
            [power_norm.', ccdf_compound(s, :).', ccdf_awgn(s, :).', ccdf_distortion_power(s, :).']);
        written_files{end+1} = file_name; %#ok<SAGROW>
        keep = ccdf_shaped(s, :) > 0 & ccdf_uniform(s, :) > 0;
        file_name = [file_prefixes{s} '_simulation.csv'];
        eepn.io.write_csv(fullfile(out_dir, file_name), 'PowerNorm,Shaped,Uniform', ...
            [power_norm(keep).', ccdf_shaped(s, keep).', ccdf_uniform(s, keep).']);
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    parameters = struct('run_profile', run_profile, 'schemes', {schemes}, 'mode', 'genie', 'num_runs', num_runs, ...
        'entropy_bits', entropy_bits, 'seeds', 'rng(12 + r, twister) for realization r, shaped and uniform', ...
        'power_norm', 'logspace(-3, log10(30), 300) times the mean EEPN distortion power of LO-PC');
    summary = struct('mean_theory', mean_theory);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files, summary);
end
