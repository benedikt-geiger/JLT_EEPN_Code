%SMOKE_TR_FEEDFORWARD_TRACKING Feed-forward timing recovery with an ideal low-pass at nu_TR
%(fig:realization:tracking markers, fig:realization:jitter_psd).
%
%   Simulation  one chain realization (noise-free unless snr_dB is set), timing recovery (compensation of
%               order P = 1, same realization as all orders P >= 1, realization_receiver_config) in each mode
%               (genie-aided, data-aided, blind) for each cut-off nu_TR: mean instantaneous EEPN error power,
%               and the PSD of the residual timing component b_{l,1} - bhat_{l,1}
%   Theory      mean EEPN distortion power for tracking up to nu_TR (eepn.theory.tracking_mean_distortion_power)
%               and the PSD of b_{l,1} above nu_TR (eepn.theory.fdpe_component_continuum_psd, p = 1)
%   Powers normalized by 2 pi Delta_nu tau_CD, PSDs by Delta_nu tau_CD^2, frequencies as nu*tau_CD.
%
%   Quick check of all three receiver modes; the paper data come from export_timing_offset_psd_for_paper.m
%   (jitter PSD) and export_timing_recovery_snr_for_paper.m (tracking).
%
%   Export: tr_ff_sweep.csv, tr_ff_reference.csv, tr_ff_jitter_psd_<cut-off>.csv and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
snr_dB = NaN;                               % NaN: noise-free (EEPN only); e.g. 13.3 adds AWGN, whose power is subtracted
num_interior_symbols = 3e6;                 % symbols between the discarded ends
seed = 101;
cutoffs = [0.2 0.65 2 6.5 20 65 200]*1e6;   % nu_TR in Hz; the sweep adds "no low-pass"
psd_cutoffs = [0.65 6.5 65]*1e6;            % cut-offs of the exported jitter PSDs
psd_tags = {'noTR', '0p65MHz', '6p5MHz', '65MHz'};
modes = {'genie', 'data_aided', 'blind'};
num_bins = 150;
nu_tau_range = [0.01 50];                   % log bins of the PSDs in nu*tau_CD
if isnan(snr_dB)
    out_dir = fullfile(eepn.io.export_folder('realization'), 'tr_ff');
else
    out_dir = fullfile(eepn.io.export_folder('realization'), 'tr_ff_awgn');
end

discard = 303000;
if num_interior_symbols < 1e6, discard = 30000; end
cfg = system_config('Terrestrial');         % noise-free unless snr_dB is set
sigma2_awgn = 0;
if ~isnan(snr_dB), cfg.snr = snr_dB; sigma2_awgn = 10^(-snr_dB/10); end
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % estimators of the data-aided and blind receivers (paper Tab. III)
cfg.mod_order = 16;
cfg.num_transmission_symbols = num_interior_symbols + 2*discard;
cfg.compensation_order = 1;                 % timing recovery
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = discard;
N_CD = cfg.CD_memory + 1;
tau_CD = N_CD/cfg.symbol_rate;
power_norm = 2*pi*cfg.linewidth*tau_CD;     % 2 pi Delta_nu tau_CD
psd_norm = cfg.linewidth*tau_CD^2;
interior = discard+1:cfg.num_transmission_symbols-discard-1;

normalized_error_power = @(y, tx) (mean(abs(y(interior) - tx(interior)).^2) - sigma2_awgn)/power_norm;

%% Theory
nu_TR_all = [cutoffs, cfg.symbol_rate/2];   % last entry: no low-pass
mean_theory = eepn.theory.tracking_mean_distortion_power(nu_TR_all*tau_CD);
nu_dense = logspace(log10(nu_tau_range(1)/tau_CD*0.9), log10(nu_tau_range(2)/tau_CD*1.1), 20000).';
bin_edges = logspace(log10(nu_tau_range(1)), log10(nu_tau_range(2)), num_bins + 1);
psd_b1 = eepn.theory.fdpe_component_continuum_psd(1, nu_dense, tau_CD, cfg.linewidth);
psd_theory = cell(1, 4);
[~, psd_theory{1}] = eepn.stats.log_bin_average(nu_dense*tau_CD, psd_b1, bin_edges);
for q = 1:3                                 % above nu_TR only; no theory below
    [~, psd_theory{q+1}] = eepn.stats.log_bin_average(nu_dense*tau_CD, psd_b1.*(nu_dense > psd_cutoffs(q)), bin_edges);
    psd_theory{q+1}(psd_theory{q+1} == 0) = NaN;
end
psd_theory = cellfun(@(psd) psd/psd_norm, psd_theory, 'UniformOutput', false);

%% Simulation
rng(seed);
[rx, tx, phi] = generate_received_symbols(cfg);
tx = tx(:);
mean_CPR = normalized_error_power(CPR(rx, tx, phi, cfg), tx);   % genie-aided CPR (paper_receiver_config)
genie_cfg = cfg;
genie_cfg.full_compensation_mode = 'phase_based';
[y, ~, components_true] = full_compensation(rx, tx, phi, genie_cfg);
mean_TR_no_lowpass = normalized_error_power(y, tx);
b1_true = components_true(:, 2);            % column p+1 = FDPE component b_{l,p}

num_sweep = numel(nu_TR_all);
mean_simulation = zeros(num_sweep, numel(modes));
b1_estimate = cell(num_sweep, numel(modes));
for k = 1:num_sweep
    for m = 1:numel(modes)
        mode_cfg = cfg;
        mode_cfg.full_compensation_mode = eepn.rx.receiver_code_mode(modes{m});
        if k <= numel(cutoffs), mode_cfg.full_compensation_cutoff_hz = cutoffs(k); end
        [y, ~, components] = full_compensation(rx, tx, phi, mode_cfg);   % tx: phase ambiguity only in blind mode
        mean_simulation(k, m) = normalized_error_power(y, tx);
        b1_estimate{k, m} = components(:, 2);
    end
end
fprintf('Mean EEPN error power / (2 pi Delta_nu tau_CD), no low-pass: genie %.4f, data-aided %.4f, blind %.4f, theory %.4f\n', ...
    mean_simulation(end, :), mean_theory(end));

% Welch PSD of the residual timing component, log-binned
nfft = min(2^21, 2^floor(log2(numel(interior)/1.5)));
welch_window = kaiser(nfft, 14);
bin_centers = sqrt(bin_edges(1:end-1).*bin_edges(2:end));
residual_psd = @(residual) eepn.stats.log_binned_welch_psd(residual(interior) - mean(residual(interior)), ...
    welch_window, nfft/2, nfft, cfg.symbol_rate, tau_CD, bin_edges, bin_centers)/psd_norm;
psd_genie = cell(1, 4);
psd_blind = cell(1, 4);
psd_genie{1} = residual_psd(b1_true);       % no timing recovery: the residual is b_{l,1} itself
psd_blind{1} = psd_genie{1};
for q = 1:3
    k = find(abs(cutoffs - psd_cutoffs(q)) < 1);
    psd_genie{q+1} = residual_psd(b1_true - b1_estimate{k, 1});
    psd_blind{q+1} = residual_psd(b1_true - b1_estimate{k, 3});
end

%% Quick look (paper figures: tikz/realization_tracking.tex, tikz/realization_jitter_psd.tex)
figure;
subplot(1, 2, 1); hold on;
plot(nu_TR_all*tau_CD, mean_simulation, 'o');
plot(nu_TR_all*tau_CD, mean_theory, 'k-');
set(gca, 'XScale', 'log'); grid on;
xlabel('\nu_{TR}\tau_{CD}'); ylabel('E\{|e_l|^2\} / (2\pi\Delta\nu\tau_{CD})');
legend([modes, {'theory'}], 'Interpreter', 'none');
subplot(1, 2, 2); hold on;
for q = 1:4
    plot(bin_centers, psd_genie{q}, '-', bin_centers, psd_blind{q}, '--', bin_centers, psd_theory{q}, 'k:');
end
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
xlabel('\nu\tau_{CD}'); ylabel('S/(\Delta\nu\tau_{CD}^2)');
title('solid: genie, dashed: blind, dotted: theory');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    eepn.io.write_csv(fullfile(out_dir, 'tr_ff_sweep.csv'), ...
        'cutoff_Hz,nuTRtauCD,Enorm_genie,Enorm_data_aided,Enorm_blind,Enorm_theory', ...
        [nu_TR_all(:), nu_TR_all(:)*tau_CD, mean_simulation, mean_theory(:)]);
    eepn.io.write_csv(fullfile(out_dir, 'tr_ff_reference.csv'), 'Enorm_CPR,Enorm_TR_genie_nolowpass', [mean_CPR, mean_TR_no_lowpass]);
    written_files = {'tr_ff_sweep.csv', 'tr_ff_reference.csv'};
    for q = 1:4
        file_name = sprintf('tr_ff_jitter_psd_%s.csv', psd_tags{q});
        eepn.io.write_csv(fullfile(out_dir, file_name), 'nutauCD,S_genie,S_blind,S_theory', ...
            [bin_centers(:), psd_genie{q}(:), psd_blind{q}(:), psd_theory{q}(:)]);
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    parameters = struct('snr_dB', snr_dB, 'num_interior_symbols', num_interior_symbols, 'discard', discard, ...
        'seed', seed, 'cutoffs_Hz', cutoffs, 'psd_cutoffs_Hz', psd_cutoffs, 'modes', {modes}, ...
        'receiver', 'realization_receiver_config: components realization of order P = 1 (N_est = 512, hop 128, Q = 15)', ...
        'welch', sprintf('kaiser(14), nfft = %d, 50 %% overlap, two-sided folded; %d log bins', nfft, num_bins), ...
        'b1', 'component of order 1; true b1 = genie component without cut-off; theory masked to nu > nu_TR');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
