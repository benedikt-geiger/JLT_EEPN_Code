%EXPORT_ORDER_PSD_FOR_PAPER PSDs of the FDPE components b_{l,p} of order p, theory and simulation
%(fig:PSD_Phase_Order; tikz/order_psd.tex, paper Sec. IV-B).
%
%   Theory      exact discrete PSD of b_{l,p}, p >= 1 (eepn.theory.fdpe_component_psd); order 0
%               (window mean of the LO phase minus phi_l): (1 - Dirichlet kernel)^2 times the LO
%               phase-noise PSD S_phi(nu), which is exported as reference; the window mean itself, which
%               CPR tracks, is the common phase
%   Simulation  Welch PSD of b_{l,p} on simulated LO phase paths (model level), log-bin averaged
%   Normalization independent of the system: frequency nu*tau_CD, PSD S(nu)/(Delta_nu tau_CD^2).
%
%   Export: order0_theory.csv, order<p>_theory.csv, order<p>_simulation.csv, common_phase_theory.csv,
%   lo_phase_noise_theory.csv (NormFrequency,NormPSD) and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = eepn.io.export_folder('order_psd');

orders = [1 2 3 4 5 10];                    % exported orders p >= 1
num_runs = 6;                               % independent LO phase paths (about 6 min in total)
num_symbols = 8e6;                          % symbols per path
seed = 1;

cfg = system_config('Terrestrial');         % normalized results do not depend on it up to O(1/N_CD^2)
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 1e3;         % only sizes cfg in init_parameter
cfg = init_parameter(cfg);
N_CD = cfg.CD_memory + 1;
T_sym = 1/cfg.symbol_rate;
tau_CD = N_CD*T_sym;
sigma2_ph = 2*pi*cfg.linewidth*T_sym;
psd_norm = cfg.linewidth*tau_CD^2;          % Delta_nu*tau_CD^2

x_theory = logspace(log10(0.03), log10(10), 1500).';   % nu*tau_CD of the theory curves (more points exceed TeX's memory)
nu_theory = x_theory/tau_CD;
welch_segment = 32*N_CD;
nfft = 2^nextpow2(2*welch_segment);
bin_edges = logspace(log10(0.03), log10(10), 300);     % log bins of the simulated curves in nu*tau_CD

%% Theory
basis = eepn.theory.orthonormal_polynomial_basis(N_CD, max(orders));
[psd_theory, autocovariance] = eepn.theory.fdpe_component_psd(sigma2_ph, basis, orders, nu_theory, T_sym);
psd_phase_noise = sigma2_ph*T_sym./(4*sin(pi*nu_theory*T_sym).^2);    % S_phi(nu)
dirichlet = sin(pi*nu_theory*N_CD*T_sym)./(N_CD*sin(pi*nu_theory*T_sym));
psd_common_phase = dirichlet.^2.*psd_phase_noise;                     % window mean of phi
psd_order_0 = (1 - dirichlet).^2.*psd_phase_noise;                    % b_{l,0} = window mean of phi minus phi_l

%% Simulation
rng(seed);
[psd_welch, variance_simulation] = eepn.sim.fdpe_component_welch_psd(cfg, basis, orders, num_runs, num_symbols, ...
    hann(welch_segment, 'periodic'), nfft);
x_welch = (0:nfft/2).'*cfg.symbol_rate/nfft*tau_CD;
% Below about 0.1/tau_CD a log bin holds a single Welch bin.
[x_simulation, psd_simulation] = eepn.stats.log_bin_average(x_welch, psd_welch, bin_edges);
fprintf('Variance of b_p, simulation / theory (p = %s): %s\n', mat2str(orders), mat2str(variance_simulation./autocovariance(1, :), 3));

%% Quick look (paper figure: tikz/order_psd.tex)
colors = lines(numel(orders));
figure; hold on;
for i = 1:numel(orders)
    plot(x_simulation, psd_simulation(:, i)/psd_norm, '-', 'Color', colors(i, :));
    plot(x_theory, psd_theory(:, i)/psd_norm, '--', 'Color', colors(i, :));
end
plot(x_theory, psd_order_0/psd_norm, 'k-', x_theory, psd_phase_noise/psd_norm, 'k:');
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on; xlim([0.03 30]); ylim([1e-9 10]);
xlabel('\nu\tau_{CD}'); ylabel('S/(\Delta\nu\tau_{CD}^2)');
title('solid: simulation, dashed: theory; black: order 0 and S_\phi');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    for i = 1:numel(orders)
        theory_file = sprintf('order%d_theory.csv', orders(i));
        simulation_file = sprintf('order%d_simulation.csv', orders(i));
        eepn.io.write_csv(fullfile(out_dir, theory_file), 'NormFrequency,NormPSD', [x_theory, psd_theory(:, i)/psd_norm]);
        eepn.io.write_csv(fullfile(out_dir, simulation_file), 'NormFrequency,NormPSD', [x_simulation, psd_simulation(:, i)/psd_norm]);
        written_files = [written_files, {theory_file, simulation_file}]; %#ok<AGROW>
    end
    eepn.io.write_csv(fullfile(out_dir, 'order0_theory.csv'), 'NormFrequency,NormPSD', [x_theory, psd_order_0/psd_norm]);
    eepn.io.write_csv(fullfile(out_dir, 'common_phase_theory.csv'), 'NormFrequency,NormPSD', [x_theory, psd_common_phase/psd_norm]);
    eepn.io.write_csv(fullfile(out_dir, 'lo_phase_noise_theory.csv'), 'NormFrequency,NormPSD', [x_theory, psd_phase_noise/psd_norm]);
    written_files = [written_files, {'order0_theory.csv', 'common_phase_theory.csv', 'lo_phase_noise_theory.csv'}];
    parameters = struct('orders', orders, 'num_runs', num_runs, 'num_symbols', num_symbols, 'seed', seed, ...
        'welch', sprintf('Hann, %d samples, 50 %% overlap, nfft = %d, log-bin averaged', welch_segment, nfft), ...
        'normalization', 'NormFrequency = nu*tau_CD, NormPSD = S(nu)/(linewidth*tau_CD^2), two-sided PSD per Hz');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
