%EXPORT_TIMING_RECOVERY_SNR_FOR_PAPER Mean SNR after the bandwidth-limited timing recovery over its cut-off frequency
%nu_TR (fig:realization:tracking, tikz/realization_tracking.tex).
%
%   Simulation  one chain realization (Terrestrial, 16-QAM, AWGN), blind compensation of order P = 1 (receiver of
%               paper Tab. III) whose estimate bhat_{l,1} passes an ideal low-pass with cut-off nu_TR;
%               SNR = -10*log10 of the mean instantaneous EEPN error power (with AWGN)
%   Theory      AWGN power plus the mean EEPN distortion power for tracking up to nu_TR
%               (eepn.theory.tracking_mean_distortion_power, paper eq. realization:tracking)
%
%   Export: tr_snr_awgn_blind.csv (nuTRtauCD,SNR_blind), tracking_theory_snr.csv (nuTRtauCD,SNRdB)
%   and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 2 min) | 'production' (about 6 min)
switch run_profile
    case 'smoke'
        nu_TR_tau_CD = [0.01 0.1 1 10];
    case 'production'
        nu_TR_tau_CD = [0.001 0.00169 0.003 0.00548 0.01 0.0173 0.03 0.0548 0.1 0.173 0.3 0.548 1 1.73 3 5.48 10];
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('realization', run_profile);

snr_dB = 13.3;
seed = 101;
num_interior_symbols = 3e6;                 % symbols between the discarded ends
discard = 303000;

cfg = system_config('Terrestrial');
cfg.snr = snr_dB;
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % estimators of the blind receiver (paper Tab. III)
cfg.mod_order = 16;
cfg.num_transmission_symbols = num_interior_symbols + 2*discard;
cfg.compensation_order = 1;                 % timing recovery
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = discard;
tau_CD = (cfg.CD_memory + 1)/cfg.symbol_rate;
sigma2_awgn = 10^(-snr_dB/10);
interior = discard+1:cfg.num_transmission_symbols-discard-1;

%% Theory
snr_of_tracking = @(x) -10*log10(sigma2_awgn + ...
    2*pi*cfg.linewidth*tau_CD*eepn.theory.tracking_mean_distortion_power(x));
x_theory = logspace(-3, 1, 161).';
snr_theory = snr_of_tracking(x_theory);

%% Simulation
rng(seed, 'twister');
[rx, tx, phi] = generate_received_symbols(cfg);
tx = tx(:);
snr_blind = zeros(size(nu_TR_tau_CD));
for k = 1:numel(nu_TR_tau_CD)
    blind_cfg = cfg;
    blind_cfg.full_compensation_mode = eepn.rx.receiver_code_mode('blind');
    blind_cfg.full_compensation_cutoff_hz = nu_TR_tau_CD(k)/tau_CD;
    compensated = full_compensation(rx, tx, phi, blind_cfg);   % tx: phase ambiguity only
    snr_blind(k) = -10*log10(mean(abs(compensated(interior) - tx(interior)).^2));
    fprintf('nu_TR tau_CD = %-7g  SNR %.4f dB, theory %.4f dB\n', nu_TR_tau_CD(k), snr_blind(k), ...
        snr_of_tracking(nu_TR_tau_CD(k)));
end

%% Quick look (paper figure: tikz/realization_tracking.tex)
figure; hold on;
plot(x_theory, snr_theory, 'k-');
plot(nu_TR_tau_CD, snr_blind, 's');
set(gca, 'XScale', 'log'); grid on;
xlabel('Normalized cut-off frequency \nu_{TR}\tau_{CD}'); ylabel('Mean SNR (dB)');
legend('Theory', 'Simulation (blind)', 'Location', 'northwest');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {'tr_snr_awgn_blind.csv', 'tracking_theory_snr.csv'};
    eepn.io.write_csv(fullfile(out_dir, written_files{1}), 'nuTRtauCD,SNR_blind', [nu_TR_tau_CD(:), snr_blind(:)]);
    eepn.io.write_csv(fullfile(out_dir, written_files{2}), 'nuTRtauCD,SNRdB', [x_theory, snr_theory(:)]);
    parameters = struct('run_profile', run_profile, 'snr_dB', snr_dB, 'seed', seed, ...
        'num_interior_symbols', num_interior_symbols, 'discard', discard, 'nu_TR_tau_CD', nu_TR_tau_CD, 'mode', 'blind');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
