%EXPORT_TIMING_OFFSET_PSD_FOR_PAPER PSD of the residual timing offset after the blind bandwidth-limited timing
%recovery (fig:realization:jitter_psd, tikz/realization_jitter_psd.tex).
%
%   Simulation  independent chain realizations (Terrestrial, 16-QAM, noise-free, with transmitter phase noise of
%               the same linewidth as the LO), blind compensation of order P = 1 (receiver of paper Tab. III) whose
%               estimate bhat_{l,1} passes an ideal low-pass with cut-off nu_TR; Welch PSD of b_{l,1} - bhat_{l,1},
%               averaged over the realizations. No timing recovery: PSD of b_{l,1} itself. The true b_{l,1} is
%               the component of order 1 of the genie-aided compensation.
%   Theory      S_{b_1}(nu) (eepn.theory.fdpe_component_continuum_psd, p = 1)
%   PSDs normalized by Delta_nu tau_CD^2, frequencies as nu*tau_CD.
%
%   Export: psd_avgTx_<cut-off>.csv (nutauCD,S_blind,S_theory; log bins), psd_theory_dense.csv (nutauCD,S)
%   and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 1 min) | 'production' (about 15 min)
switch run_profile
    case 'smoke'
        seeds = 101;
    case 'production'
        seeds = 101:124;
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = fullfile(eepn.io.export_folder('realization', run_profile), 'tr_ff_smoke');   % folder read by the TikZ file

cutoffs = [0.65 6.5 65]*1e6;                % nu_TR in Hz
tags = {'noTR', '0p65MHz', '6p5MHz', '65MHz'};
num_interior_symbols = 3e6;                 % symbols between the discarded ends
discard = 303000;
num_bins = 100;
nu_tau_range = [0.01 50];                   % log bins of the PSDs in nu*tau_CD

cfg = system_config('Terrestrial');         % noise-free
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % estimators of the blind receiver (paper Tab. III)
cfg.linewidth_Tx = cfg.linewidth;           % transmitter phase noise as strong as the LO phase noise
cfg.mod_order = 16;
cfg.num_transmission_symbols = num_interior_symbols + 2*discard;
cfg.compensation_order = 1;                 % timing recovery
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = discard;
tau_CD = (cfg.CD_memory + 1)/cfg.symbol_rate;
psd_norm = cfg.linewidth*tau_CD^2;
interior = discard+1:cfg.num_transmission_symbols-discard-1;

%% Theory
bin_edges = logspace(log10(nu_tau_range(1)), log10(nu_tau_range(2)), num_bins + 1);
bin_centers = sqrt(bin_edges(1:end-1).*bin_edges(2:end));
nu_fine = logspace(log10(nu_tau_range(1)/tau_CD*0.9), log10(nu_tau_range(2)/tau_CD*1.1), 20000).';
[~, psd_theory] = eepn.stats.log_bin_average(nu_fine*tau_CD, ...
    eepn.theory.fdpe_component_continuum_psd(1, nu_fine, tau_CD, cfg.linewidth), bin_edges);
psd_theory = psd_theory/psd_norm;           % averaged over the bins of the simulation
x_dense = logspace(-2, log10(30), 1200).';  % curve of the figure, not binned
psd_theory_dense = eepn.theory.fdpe_component_continuum_psd(1, x_dense/tau_CD, tau_CD, cfg.linewidth)/psd_norm;

%% Simulation
nfft = min(2^21, 2^floor(log2(numel(interior)/1.5)));
welch_window = kaiser(nfft, 14);
residual_psd = @(residual) eepn.stats.log_binned_welch_psd(residual(interior) - mean(residual(interior)), ...
    welch_window, nfft/2, nfft, cfg.symbol_rate, tau_CD, bin_edges, bin_centers)/psd_norm;
psd_simulation = zeros(num_bins, numel(tags));
for r = 1:numel(seeds)
    rng(seeds(r), 'twister');
    [rx, tx, phi] = generate_received_symbols(cfg);
    tx = tx(:);
    genie_cfg = cfg;
    genie_cfg.full_compensation_mode = 'phase_based';
    [~, ~, components_true] = full_compensation(rx, tx, phi, genie_cfg);
    b1_true = components_true(:, 2);        % column p+1 = FDPE component b_{l,p}
    psd_simulation(:, 1) = psd_simulation(:, 1) + residual_psd(b1_true)/numel(seeds);
    for q = 1:numel(cutoffs)
        blind_cfg = cfg;
        blind_cfg.full_compensation_mode = eepn.rx.receiver_code_mode('blind');
        blind_cfg.full_compensation_cutoff_hz = cutoffs(q);
        [~, ~, components] = full_compensation(rx, tx, phi, blind_cfg);   % tx: phase ambiguity only
        psd_simulation(:, q+1) = psd_simulation(:, q+1) + residual_psd(b1_true - components(:, 2))/numel(seeds);
    end
    fprintf('Realization %d/%d done\n', r, numel(seeds));
end

%% Quick look (paper figure: tikz/realization_jitter_psd.tex)
figure; hold on;
plot(bin_centers, psd_simulation, '-');
plot(x_dense, psd_theory_dense, 'k--');
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
xlabel('\nu\tau_{CD}'); ylabel('S(\nu)/(\Delta\nu\tau_{CD}^2)');
legend([{'No TR'}, compose('TR: \\nu_{TR}\\tau_{CD} = %.2g', cutoffs*tau_CD), {'Theory S_{b_1}(\nu)'}], 'Location', 'southwest');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {'psd_theory_dense.csv'};
    eepn.io.write_csv(fullfile(out_dir, 'psd_theory_dense.csv'), 'nutauCD,S', [x_dense, psd_theory_dense]);
    for q = 1:numel(tags)
        file_name = sprintf('psd_avgTx_%s.csv', tags{q});
        eepn.io.write_csv(fullfile(out_dir, file_name), 'nutauCD,S_blind,S_theory', ...
            [bin_centers(:), psd_simulation(:, q), psd_theory(:)]);
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    parameters = struct('run_profile', run_profile, 'seeds', seeds, 'num_interior_symbols', num_interior_symbols, ...
        'discard', discard, 'cutoffs_Hz', cutoffs, 'mode', 'blind', ...
        'welch', sprintf('kaiser(14), nfft = %d, 50 %% overlap, two-sided folded; %d log bins', nfft, num_bins));
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
