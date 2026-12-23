%EXPORT_BLOCK_ERROR_POWER_CCDF_FOR_PAPER CCDF of the per-block average EEPN error power after CPR for the genie-aided,
%data-aided and blind receiver (fig:block:ccdf, simulation curves of tikz/block_ccdf.tex).
%
%   Simulation  independent chain realizations (Terrestrial, uniform 16-QAM, noise-free, receivers of paper
%               Tab. III); CCDF of the instantaneous EEPN error power |e_l|^2 and of its average over blocks of
%               B = 0.25, 1, 4, 8 N_CD symbols, pooled over the realizations. Sliding blocks with stride N_CD/4.
%   Power = power / E{sigma2_EEPN,l} of LO-PC. The theory curves of the figure come from
%   export_error_power_ccdf_for_paper.m and export_satterthwaite_awgn_for_paper.m.
%
%   Export: block_ccdf_<mode>_CPR.csv (Power, CCDF of |e_l|^2, CCDF for each B; read by column index, NaN where
%   fewer than min_hits samples exceed the threshold) and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
modes = {'genie', 'data_aided', 'blind'};
run_profile = 'smoke';                      % 'smoke' (about 1 min) | 'production' (about 2 h)
switch run_profile
    case 'smoke'
        num_runs = 1;
        num_symbols = [1e6 1e6 1e6];        % per run, one entry per mode
        seed_offsets = [11 11 11];          % run r of a mode uses seed seed_offset + r
    case 'production'
        num_runs = 300;
        num_symbols = [1e7 1e6 1e6];        % the genie-aided curve resolves the tail of the long blocks
        seed_offsets = [2011 11 11];
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('blocklength_sim', run_profile);

block_lengths_N_CD = [0.25 1 4 8];          % B/N_CD
power_norm = logspace(log10(0.03), log10(40), 160).';   % thresholds in units of the mean of LO-PC
min_hits = 10;

cfg = system_config('Terrestrial');         % physical system, noise-free: isolates EEPN
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % receivers of paper Tab. III
cfg.mod_order = 16;
cfg.num_transmission_symbols = num_symbols(1);
cfg = init_parameter(cfg);
N_CD = cfg.CD_memory + 1;
B = round(block_lengths_N_CD*N_CD);
stride = round(N_CD/4);
mean_LOPC = calculate_theoretical_moments(eepn.theory.derived_eigenvalues(cfg, 'LOPC'), cfg);

num_modes = numel(modes);

%% Simulation
ccdf = zeros(numel(power_norm), 1 + numel(B), num_modes);
for m = 1:num_modes
    cfg.num_transmission_symbols = num_symbols(m);   % the genie-aided run may be longer
    cfg = init_parameter(cfg);
    cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);
    counts = zeros(numel(power_norm), 1 + numel(B));
    num_samples = zeros(1, 1 + numel(B));
    for r = 1:num_runs
        rng(seed_offsets(m) + r, 'twister');
        error_power = eepn.sim.instantaneous_error_power(cfg, {'CPR'}, modes{m});
        normalized_error_power = error_power{1}/mean_LOPC;
        counts(:, 1) = counts(:, 1) + eepn.stats.count_exceedances(normalized_error_power, power_norm);
        num_samples(1) = num_samples(1) + numel(normalized_error_power);
        for b = 1:numel(B)
            block_error_power = eepn.stats.block_average(normalized_error_power, B(b), stride);
            counts(:, 1 + b) = counts(:, 1 + b) + eepn.stats.count_exceedances(block_error_power, power_norm);
            num_samples(1 + b) = num_samples(1 + b) + numel(block_error_power);
        end
        fprintf('%s: realization %d/%d done\n', modes{m}, r, num_runs);
    end
    mode_ccdf = counts./num_samples;
    mode_ccdf(counts < min_hits) = NaN;
    ccdf(:, :, m) = mode_ccdf;
end

%% Quick look (paper figure: tikz/block_ccdf.tex)
colors = lines(1 + numel(B));
mode_styles = {'-', 'o', 'x'};              % genie-aided, data-aided, blind
figure; hold on;
for m = 1:num_modes
    for b = 1:1 + numel(B)
        curves(b) = plot(power_norm, ccdf(:, b, m), mode_styles{m}, 'Color', colors(b, :), 'MarkerSize', 4); %#ok<SAGROW>
    end
end
set(gca, 'XScale', 'log', 'YScale', 'log'); ylim([1e-4 1]); grid on;
xlabel('Per-block average EEPN error power / mean EEPN distortion power of LO-PC'); ylabel('CCDF');
title('CPR; lines: genie-aided, circles: data-aided, crosses: blind');
legend(curves, [{'Instantaneous'}, compose('B = %g N_{CD}', block_lengths_N_CD)], 'Location', 'southwest');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    header = strjoin([{'Power', 'CCDF_error_power'}, compose('CCDF_B%g', block_lengths_N_CD)], ',');
    for m = 1:num_modes
        file_name = sprintf('block_ccdf_%s_CPR.csv', modes{m});
        eepn.io.write_csv(fullfile(out_dir, file_name), header, [power_norm, ccdf(:, :, m)]);
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    parameters = struct('run_profile', run_profile, 'scheme', 'CPR', 'modes', {modes}, 'num_runs', num_runs, ...
        'num_symbols', num_symbols, 'seeds', 'rng(seed_offset + r, twister) for realization r', ...
        'seed_offsets', seed_offsets, 'B', B, 'stride', stride, 'min_hits', min_hits);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
