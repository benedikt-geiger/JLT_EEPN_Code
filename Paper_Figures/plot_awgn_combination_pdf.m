%PLOT_AWGN_COMBINATION_PDF PDF of the per-block average error power for AWGN only, EEPN only and both, CPR
%(fig:block:awgn, eepn_jlt_shared tikz/block_awgn_pdf.tex; paper eq. awgn:superposition).
%
%   Simulation  AWGN only: average of |n_AWGN,l|^2 over disjoint blocks of B symbols. The full-system
%               simulation of EEPN only and both is export_block_error_power_pdf_for_paper.m.
%   Theory      AWGN Gamma(B, sigma2_AWGN/B); EEPN generalized chi-square with the coarse-grid
%               eigenvalues of Abar(B); both: product of the characteristic functions (FFT inversion)
%   Absolute powers (unit symbol power), SNR of the Terrestrial preset.
%
%   Export: awgn_pdf_theory.csv (Power,PDF_awgn,PDF_eepn,PDF_both), awgn_pdf_simulation_awgn.csv
%   (Power,PDF), EEPN_AWGN_PDF.png and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 15 s) | 'production' (about 10 min)
switch run_profile
    case 'smoke'
        num_blocks = 1500;                  % disjoint blocks
    case 'production'
        num_blocks = 120000;
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('awgn_pdf', run_profile);

B = 50000;                                  % block length in symbols
N_coarse = 52;                              % coarse grid N' (even)
n_fft = 2^16;                               % points of the FFT inversion
num_export_points = 1500;
seed = 1;

cfg = system_config('Terrestrial', 'UseSNR', true);
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 1;           % only sizes cfg in init_parameter
cfg = init_parameter(cfg);
N_CD = cfg.CD_memory + 1;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
sigma2_awgn = cfg.system_noise_power;       % 10^(-SNR/10) at unit symbol power
K = N_CD/(N_coarse + 1);                    % spectral scale factor N_CD/N'_CD
B_coarse = max(1, round(B/K));

%% Theory
w = sigma2_ph*eepn.theory.block_eigenvalues(eepn.theory.gram_matrix('CPR', N_coarse), K, B_coarse);   % absolute power
mean_eepn = sum(w);
variance_eepn = 2*sum(w.^2);
x_end = mean_eepn + sigma2_awgn + 40*sqrt(variance_eepn);
[x, t] = eepn.dist.inversion_grid(0, x_end, n_fft);
log_cf_eepn = eepn.dist.generalized_chi2_log_cf(w, t);
log_cf_awgn = -B*log(1 - 1i*(sigma2_awgn/B)*t);
pdf_eepn = eepn.dist.pdf_from_log_characteristic_function(log_cf_eepn, t, 0);
pdf_awgn = eepn.dist.pdf_from_log_characteristic_function(log_cf_awgn, t, 0);
pdf_both = eepn.dist.pdf_from_log_characteristic_function(log_cf_eepn + log_cf_awgn, t, 0);

%% Simulation
rng(seed);
block_awgn = zeros(num_blocks, 1);
for k = 1:num_blocks
    block_awgn(k) = mean((randn(B, 1).^2 + randn(B, 1).^2)*(sigma2_awgn/2));   % (1/B) sum |n_AWGN,l|^2
end
fprintf('Mean block power of AWGN, simulation / theory: %.4f\n', mean(block_awgn)/sigma2_awgn);

% Histogram bins of a third of the theoretical standard deviation.
[histogram_centers, histogram_values] = eepn.stats.histogram_pdf(block_awgn, sigma2_awgn/sqrt(B)/3);
occupied = histogram_values > 0;

%% Quick look (exported as EEPN_AWGN_PDF.png; lines: theory, markers: simulation)
colors = lines(3);
theory = {pdf_awgn, pdf_eepn, pdf_both};
figure_handle = figure; hold on;
kind_lines = gobjects(1, 3);
plot(histogram_centers(occupied), histogram_values(occupied), 'o', 'Color', colors(1, :), 'MarkerSize', 3);
for i = 1:3
    kind_lines(i) = plot(x, theory{i}, '-', 'Color', colors(i, :));
end
set(gca, 'YScale', 'log'); grid on; xlim([0 0.07]);
peak = max([pdf_awgn; pdf_eepn; pdf_both]);
ylim([peak*1e-7, peak*30]);
xlabel('Per-block average error power'); ylabel('PDF');
legend(kind_lines, {'AWGN only', 'EEPN only', 'AWGN and EEPN'}, 'Location', 'northwest');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    keep = find(max([pdf_awgn, pdf_eepn, pdf_both], [], 2) > peak*1e-9);
    keep = keep(unique(round(linspace(1, numel(keep), num_export_points))));
    eepn.io.write_csv(fullfile(out_dir, 'awgn_pdf_theory.csv'), 'Power,PDF_awgn,PDF_eepn,PDF_both', ...
        [x(keep), pdf_awgn(keep), pdf_eepn(keep), pdf_both(keep)]);
    eepn.io.write_csv(fullfile(out_dir, 'awgn_pdf_simulation_awgn.csv'), 'Power,PDF', ...
        [histogram_centers(occupied).', histogram_values(occupied).']);
    written_files = {'awgn_pdf_theory.csv', 'awgn_pdf_simulation_awgn.csv', 'EEPN_AWGN_PDF.png'};
    exportgraphics(figure_handle, fullfile(out_dir, 'EEPN_AWGN_PDF.png'), 'Resolution', 300);
    parameters = struct('run_profile', run_profile, 'scheme', 'CPR', 'num_blocks', num_blocks, 'B', B, 'N_coarse', N_coarse, 'B_coarse', B_coarse, ...
        'n_fft', n_fft, 'seed', seed, 'sigma2_ph', sigma2_ph, 'sigma2_awgn', sigma2_awgn);
    summary = struct('mean_eepn_theory', mean_eepn, 'mean_eepn_exact_CPR', sigma2_ph*(N_CD^2 - 1)/(6*N_CD), ...
        'mean_eepn_exact_LOPC', sigma2_ph*(N_CD^2 - 1)/(4*N_CD));
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files, summary);
end
