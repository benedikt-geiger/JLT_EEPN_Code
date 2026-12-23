%EXPORT_ERROR_POWER_ACF_FOR_PAPER ACF and PSD of the instantaneous EEPN error power |e_l|^2 for the
%compensation schemes of paper Tab. II (fig:instantaneous:acf, fig:statistics:psd; Sec. IX-A).
%
%   Theory      R(dl) = E^2 + C(dl) + J(dl): autocovariance C of the EEPN distortion power exact
%               (eepn.theory.exact_autocovariance), ACF J of the data-induced fluctuation of the
%               instantaneous EEPN error power by Monte Carlo over LO phase windows (Gaussian
%               symbols), scaled so that J(0) = E^2 + C(0) exactly (control variate)
%   Simulation  full chain with Gaussian symbols and genie-aided receivers (paper Tab. III); ACF of
%               |e_l|^2 (centred and raw) averaged over the runs acf_seeds, 95 % confidence interval of the
%               raw ACF over these runs, Welch PSD averaged over the runs psd_seeds
%   PSDs of theory and simulation are averaged over the same logarithmic frequency bins.
%
%   Export per case (LOPC, CPR, TR, AF; AF: P = 8): _acf_simulation, _acf_theory (Lag,NormACF[,NormC,NormJ]; NormACF = (C+J)/E^2),
%   _raw_acf and _acf_lonorm (R(dl), raw and divided by E_LO^2), _psd_simulation, _psd_theory
%   (S/(sigma_ph^4 N_CD^2 tau_CD) over nu*tau_CD), _psd_lonorm_* (S/(E_LO^2 tau_CD)); run_info_<script>.json.
%   E_LO = mean EEPN distortion power of LO-PC.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
run_profile = 'smoke';                      % 'smoke' (about 1 min) | 'production' (about 15 min)
switch run_profile
    case 'smoke'
        acf_seeds = 1001; psd_seeds = 1001; num_symbols = 1e6; num_J_windows = 400;
    case 'production'
        acf_seeds = 1001:1064; psd_seeds = 12:19; num_symbols = 2e6; num_J_windows = 800;   % one seed per run
    otherwise
        error('Unknown run_profile "%s".', run_profile);
end
out_dir = eepn.io.export_folder('error_power_acf_4cases', run_profile);   % eepn_jlt_shared/data only for 'production'

schemes = {'LOPC', 'CPR', 'TR', 'AF8'};     % paper Tab. II; AF<P> = compensation of order P
file_prefixes = {'LOPC', 'CPR', 'TR', 'AF'};   % as read by the TikZ files
J_seed = 11;                                % Monte Carlo of J
J_batch_size = 200;

cfg = system_config('Terrestrial');         % physical system, noise-free: isolates EEPN
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);     % receiver of paper Tab. III
cfg.num_transmission_symbols = num_symbols;
cfg = init_parameter(cfg);
% At least one filter block: the overlap-add filter leaves the first and last block half empty.
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);
N = cfg.CD_memory;                          % paper N
N_CD = N + 1;
M = N/2;
T_sym = 1/cfg.symbol_rate;
tau_CD = N_CD*T_sym;
sigma2_ph = 2*pi*cfg.linewidth*T_sym;
psd_norm = sigma2_ph^2*N_CD^2*tau_CD;

J_max = round(N_CD/4);                      % the DFT on the grid f_k is cyclic; J is negligible beyond (about 1e-7 J(0))
lags_J = unique([0:100, round(logspace(log10(101), log10(J_max), 30))]).';
lags_exp = unique([0:40, round(logspace(log10(41), log10(1.5*N_CD), 160))]).';   % normalized ACF, simulation
lags_lin = unique([0:10, round(linspace(0, 1.5*N, 241))]).';                    % raw ACF R(dl)
lags_theory = unique([0:200, round(logspace(log10(201), log10(1.5*N_CD), 300))]).';
welch_segment = 16*N_CD;
nfft = 2^nextpow2(2*welch_segment);
bin_edges = logspace(-2, log10(N_CD/2), 150);   % log bins in nu*tau_CD

num_schemes = numel(schemes);

%% Theory
C = zeros(N + 1, num_schemes);
mean_theory = zeros(1, num_schemes);
for s = 1:num_schemes
    [C(:, s), mean_theory(s)] = eepn.theory.exact_autocovariance(cfg, schemes{s});
end
rng(J_seed, 'twister');
J = eepn.sim.data_induced_acf(sigma2_ph, N_CD, schemes, lags_J, num_J_windows, J_batch_size);
J = J./J(1, :).*(mean_theory.^2 + C(1, :)); % control variate: J(0) = E{sigma^4} = E^2 + C(0) exactly (kappa = 2)

C_at = @(lags) C(min(lags, N) + 1, :).*(lags <= N);
J_at = @(lags) interp1(lags_J, J, min(lags, J_max), 'pchip').*(lags <= J_max);
C_theory = C_at(lags_theory);
J_theory = J_at(lags_theory);
acf_theory = (C_theory + J_theory)./mean_theory.^2;
R_theory = mean_theory.^2 + C_at(lags_lin) + J_at(lags_lin);
R_minus_J_theory = mean_theory.^2 + C_at(lags_lin);
J_all_lags = J_at((0:N).');
psd_C_welch_grid = zeros(nfft/2 + 1, num_schemes);
psd_J_welch_grid = zeros(nfft/2 + 1, num_schemes);
for s = 1:num_schemes
    psd_C_welch_grid(:, s) = eepn.theory.psd_on_fft_grid(C(:, s), nfft, T_sym);
    psd_J_welch_grid(:, s) = eepn.theory.psd_on_fft_grid(J_all_lags(:, s), nfft, T_sym);
end

%% Simulation
run_seeds = union(psd_seeds, acf_seeds);
num_acf_runs = numel(acf_seeds);
acf_simulation = zeros(numel(lags_exp), num_schemes);
raw_acf_runs = zeros(numel(lags_lin), num_schemes, num_acf_runs);
psd_welch = zeros(nfft/2 + 1, num_schemes);
mean_simulation = zeros(numel(run_seeds), num_schemes);
for r = 1:numel(run_seeds)
    acf_run = find(acf_seeds == run_seeds(r));      % empty: this run only enters the PSD
    is_psd_run = ismember(run_seeds(r), psd_seeds);
    rng(run_seeds(r), 'twister');
    cfg.Tx_symbols = (randn(num_symbols, 1) + 1j*randn(num_symbols, 1))/sqrt(2);   % Gaussian symbols, kappa = 2
    error_power = eepn.sim.instantaneous_error_power(cfg, schemes, 'genie');
    for s = 1:num_schemes
        mean_simulation(r, s) = mean(error_power{s});
        fluctuation = error_power{s} - mean_simulation(r, s);
        if ~isempty(acf_run)
            acf_simulation(:, s) = acf_simulation(:, s) + ...
                eepn.stats.autocorrelation_estimate(fluctuation, lags_exp).'/mean_simulation(r, s)^2/num_acf_runs;
            raw_acf_runs(:, s, acf_run) = eepn.stats.autocorrelation_estimate(error_power{s}, lags_lin);
        end
        if is_psd_run
            two_sided = pwelch(fluctuation, hann(welch_segment, 'periodic'), welch_segment/2, nfft, cfg.symbol_rate, 'twosided');
            psd_welch(:, s) = psd_welch(:, s) + two_sided(1:nfft/2+1)/numel(psd_seeds);
        end
    end
    fprintf('Run %d/%d done\n', r, numel(run_seeds));
end
R_simulation = mean(raw_acf_runs, 3);
R_confidence = tinv(0.975, num_acf_runs - 1)*std(raw_acf_runs, 0, 3)/sqrt(num_acf_runs);   % NaN for a single run
fprintf('Mean instantaneous EEPN error power, simulation / theory (%s): %s\n', strjoin(schemes, ', '), ...
    mat2str(mean(mean_simulation, 1)./mean_theory, 4));

x_welch = (0:nfft/2).'*cfg.symbol_rate/nfft*tau_CD;
[x_bins, binned] = eepn.stats.log_bin_average(x_welch, [psd_welch, psd_C_welch_grid, psd_J_welch_grid], bin_edges);
psd_simulation = binned(:, 1:num_schemes);
psd_C = binned(:, num_schemes+1:2*num_schemes);
psd_J = binned(:, 2*num_schemes+1:end);

%% Quick look (paper figures: tikz/error_power_acf.tex, tikz/error_power_psd.tex)
colors = lines(num_schemes);
figure; hold on;
scheme_lines = gobjects(1, num_schemes);
for s = 1:num_schemes
    scheme_lines(s) = plot(max(lags_theory, 0.5), acf_theory(:, s), '-', 'Color', colors(s, :));
    plot(max(lags_exp, 0.5), acf_simulation(:, s), 'o', 'Color', colors(s, :), 'MarkerSize', 3);
end
set(gca, 'XScale', 'log'); grid on;
xlabel('Lag \Delta\ell'); ylabel('(R(\Delta\ell) - E^2)/E^2');
title('ACF of the instantaneous EEPN error power: lines theory, markers simulation');
legend(scheme_lines, schemes);
figure; hold on;
for s = 1:num_schemes
    plot(x_bins, (psd_C(:, s) + psd_J(:, s))/psd_norm, '-', 'Color', colors(s, :));
    plot(x_bins, psd_simulation(:, s)/psd_norm, '.', 'Color', colors(s, :));
end
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
xlabel('\nu\tau_{CD}'); ylabel('S/(\sigma_{ph}^4 N_{CD}^2 \tau_{CD})');
title('PSD of the instantaneous EEPN error power: lines theory, dots simulation');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    E_LO_squared = mean_theory(1)^2;
    psd_norm_LO = mean_theory(1)^2*tau_CD;
    written_files = {};
    for s = 1:num_schemes
        raw_table = [R_theory(:, s), R_minus_J_theory(:, s), repmat(mean_theory(s)^2, numel(lags_lin), 1), ...
                     R_simulation(:, s), R_simulation(:, s) - R_confidence(:, s), R_simulation(:, s) + R_confidence(:, s)];
        raw_header = 'Lag,R_theory,RminusJ_theory,Plateau,R_sim,R_sim_lo,R_sim_hi';
        psd_theory_table = [x_bins, psd_C(:, s) + psd_J(:, s), psd_C(:, s), psd_J(:, s)];
        prefix = file_prefixes{s};
        eepn.io.write_csv(fullfile(out_dir, [prefix '_acf_lonorm.csv']), raw_header, [lags_lin, raw_table/E_LO_squared]);
        eepn.io.write_csv(fullfile(out_dir, [prefix '_raw_acf.csv']), raw_header, [lags_lin, raw_table]);
        eepn.io.write_csv(fullfile(out_dir, [prefix '_acf_simulation.csv']), 'Lag,NormACF', [lags_exp, acf_simulation(:, s)]);
        eepn.io.write_csv(fullfile(out_dir, [prefix '_acf_theory.csv']), 'Lag,NormACF,NormC,NormJ', ...
            [lags_theory, acf_theory(:, s), C_theory(:, s)/mean_theory(s)^2, J_theory(:, s)/mean_theory(s)^2]);
        eepn.io.write_csv(fullfile(out_dir, [prefix '_psd_simulation.csv']), 'NormFrequency,NormPSD', [x_bins, psd_simulation(:, s)/psd_norm]);
        eepn.io.write_csv(fullfile(out_dir, [prefix '_psd_theory.csv']), 'NormFrequency,NormPSD,NormC,NormJ', ...
            [x_bins, psd_theory_table(:, 2:end)/psd_norm]);
        eepn.io.write_csv(fullfile(out_dir, [prefix '_psd_lonorm_simulation.csv']), 'NormFrequency,NormPSD', [x_bins, psd_simulation(:, s)/psd_norm_LO]);
        eepn.io.write_csv(fullfile(out_dir, [prefix '_psd_lonorm_theory.csv']), 'NormFrequency,NormPSD,NormC,NormJ', ...
            [x_bins, psd_theory_table(:, 2:end)/psd_norm_LO]);
        written_files = [written_files, strcat(prefix, {'_acf_lonorm.csv', '_raw_acf.csv', '_acf_simulation.csv', ...
            '_acf_theory.csv', '_psd_simulation.csv', '_psd_theory.csv', '_psd_lonorm_simulation.csv', '_psd_lonorm_theory.csv'})]; %#ok<AGROW>
    end
    parameters = struct('run_profile', run_profile, 'acf_seeds', acf_seeds, 'psd_seeds', psd_seeds, 'num_symbols', num_symbols, ...
        'num_J_windows', num_J_windows, 'J_seed', J_seed, 'schemes', {schemes}, 'mode', 'genie', 'symbols', 'Gaussian (kappa = 2)', ...
        'welch', sprintf('Hann, %d samples, 50 %% overlap, nfft = %d', welch_segment, nfft), ...
        'normalization', 'NormACF = (R - E^2)/E^2; NormPSD = S/(sigma_ph^4 N_CD^2 tau_CD); lonorm: R/E_LO^2, S/(E_LO^2 tau_CD)');
    summary = struct('mean_theory', mean_theory, 'mean_simulation', mean(mean_simulation, 1));
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files, summary);
end
