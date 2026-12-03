%SCRATCH_SHORTENING_FACTOR_TR_BANDWIDTH Check of Fred's Fig. 9 (JLT_fbuchali.docx): shortening factor
%of the EEPN error vs. the timing-recovery bandwidth.
%
%   Fred's definition  SF = 1 + 2 sum_{t>=1} rho_t, rho = normalized autocovariance of |e_l| (his
%                      "absolute value of the amplitude error"); "SF of LF noise" uses only the slow
%                      (low-frequency) part, "fraction of LF noise" = its share of the variance.
%   Here               same quantities for |e_l| and for the instantaneous EEPN error power |e_l|^2:
%                      C_tot(dl) = autocovariance of the series (Monte Carlo, FFT), C_LF(dl) = C_tot for
%                      dl >= fit_lags(1), extrapolated to small lags by a quadratic fit over fit_lags
%                      (removes the narrow data-induced peak J), fraction LF = C_LF(0)/C_tot(0),
%                      SF_LF = sum_dl C_LF(dl)/C_LF(0) (= correlation time gamma_0 for |e|^2),
%                      SF_tot = sum_dl C_tot(dl)/C_tot(0), sums over |dl| <= sum_lag.
%   Schemes            genie-aided CPR, genie-aided TR with an ideal low-pass at nu_TR on the timing
%                      component (Fred's bandwidths), genie-aided TR without low-pass. Noise-free,
%                      16-QAM, Terrestrial preset (= Fred's Metro: 130 GBd, 115 kHz, 54 ns/nm).
%   Theory             gamma_0/N_CD = 5/7 (CPR), 250/363 (TR) for |e|^2 (exact C(dl) of the distortion
%                      power); mean E{sigma2}(nu_TR) from eepn.theory.tracking_mean_distortion_power.
%
%   Shortening factors: eepn.stats.shortening_factors. Writes nothing; results stay in the
%   workspace (table "results", curves rho_tot, rho_LF).

clear; close all;
addpath('..'); addpath('../configs');

%% Parameters
num_interior_symbols = 2e6;
num_segments = 4;                           % SF per segment -> spread (standard error)
seed = 201;
cutoffs = [0.1 0.65 6.5 65 650]*1e6;        % nu_TR in Hz (Fred's TE bandwidths)
fit_lags = 50:1000;                         % lags for the extrapolation of the slow part to dl = 0

discard = 303000;
cfg = timing_bandwidth_config('Terrestrial', num_interior_symbols + 2*discard);   % noise-free, 16-QAM
cfg = init_parameter(cfg);
cfg = timing_recovery_preset(cfg, 'terrestrial_iterative');
cfg.discard_symbols_analysis = discard;
N = cfg.CD_memory;                          % paper N
N_CD = N + 1;
tau_CD = N_CD/cfg.symbol_rate;
power_norm = 2*pi*cfg.linewidth*tau_CD;     % 2 pi Delta_nu tau_CD
sum_lag = round(1.5*N_CD);                 % low-pass TR (nu_TR*tau_CD ~ 0.4) stays correlated beyond N
max_lag = round(1.5*N_CD);
interior = discard+1:cfg.num_transmission_symbols-discard-1;

%% Chain and receivers
rng(seed);
[rx, tx, phi, rx_up] = generate_received_symbols(cfg);
tx = tx(:);
genie = cfg;
genie.CPR_mode = 'phase_based';
genie.timing_recovery_mode = 'phase_based';

labels = [{'CPR'}, arrayfun(@(c) sprintf('TR %g MHz', c/1e6), cutoffs, 'UniformOutput', false), {'TR (no low-pass)'}];
nu_TR = [0, cutoffs, Inf];
errors = cell(1, numel(labels));
y = CPR(rx, tx, phi, genie);
errors{1} = y(interior) - tx(interior);
for k = 1:numel(cutoffs)
    tr_cfg = genie;
    tr_cfg.timing_recovery_cutoff_hz = cutoffs(k);
    y = timing_recovery(rx, rx_up, tx, phi, tr_cfg);
    errors{k+1} = y(interior) - tx(interior);
end
y = timing_recovery(rx, rx_up, tx, phi, genie);
errors{end} = y(interior) - tx(interior);
clear y rx rx_up phi;

%% Autocovariances and shortening factors
quantities = {'abs', 'power'};              % |e_l| (Fred) and |e_l|^2
num_cases = numel(labels);
lags = (0:max_lag).';
rho_tot = struct('abs', zeros(max_lag+1, num_cases), 'power', zeros(max_lag+1, num_cases));
rho_LF = rho_tot;
sf = struct();
for q = 1:2
    sf.(quantities{q}) = zeros(num_cases, 3);        % [SF_LF, fraction LF, SF_tot]
    sf_seg.(quantities{q}) = zeros(num_cases, 3, num_segments);
end
mean_power = zeros(num_cases, 1);
segment_length = floor(numel(interior)/num_segments);
for c = 1:num_cases
    mean_power(c) = mean(abs(errors{c}).^2);
    for q = 1:2
        if q == 1, series = abs(errors{c}); else, series = abs(errors{c}).^2; end
        [sf.(quantities{q})(c, :), rho_tot.(quantities{q})(:, c), rho_LF.(quantities{q})(:, c)] = ...
            eepn.stats.shortening_factors(series, max_lag, sum_lag, fit_lags);
        for g = 1:num_segments
            segment = series((g-1)*segment_length + (1:segment_length));
            sf_seg.(quantities{q})(c, :, g) = eepn.stats.shortening_factors(segment, max_lag, sum_lag, fit_lags);
        end
    end
end

%% Theory
[C_CPR, E_CPR] = eepn.theory.exact_autocovariance(cfg, 'CPR');
[C_TR, E_TR] = eepn.theory.exact_autocovariance(cfg, 'TR');
gamma0_theory = [sum([C_CPR; C_CPR(2:end)])/C_CPR(1), sum([C_TR; C_TR(2:end)])/C_TR(1)];
mean_theory = [E_CPR/power_norm, eepn.theory.tracking_mean_distortion_power(cutoffs*tau_CD), E_TR/power_norm];

%% Table
standard_error = @(name) std(sf_seg.(name), 0, 3)/sqrt(num_segments);
se_abs = standard_error('abs');
se_pow = standard_error('power');
results = table(labels.', nu_TR.'/1e6, nu_TR.'*tau_CD, ...
    sf.abs(:, 1), se_abs(:, 1), sf.abs(:, 2), sf.abs(:, 3), ...
    sf.power(:, 1), se_pow(:, 1), sf.power(:, 2), sf.power(:, 3), ...
    mean_power/power_norm, mean_theory(:), -10*log10(mean_power), ...
    'VariableNames', {'scheme', 'nu_TR_MHz', 'nu_TR_tau_CD', ...
    'SF_LF_abs', 'SE_SF_LF_abs', 'fracLF_abs', 'SF_tot_abs', ...
    'SF_LF_pow', 'SE_SF_LF_pow', 'fracLF_pow', 'SF_tot_pow', ...
    'Enorm_sim', 'Enorm_theory', 'SNR_EEPN_dB'});
disp(results);
fprintf('Theory gamma_0 (|e|^2, slow part): CPR %.0f (5/7 N_CD = %.0f), TR %.0f (250/363 N_CD = %.0f)\n', ...
    gamma0_theory(1), 5/7*N_CD, gamma0_theory(2), 250/363*N_CD);

%% Figures
colors = [0 0 0; parula(numel(cutoffs)+1)];
colors = colors([1, 2:end-1, end], :);
figure('Position', [100 100 1100 420]);
titles = {'|e_l| (Fred)', '|e_l|^2'};
for q = 1:2
    subplot(1, 2, q); hold on;
    for c = 1:num_cases
        plot(lags, rho_tot.(quantities{q})(:, c), '-', 'Color', colors(c, :), 'LineWidth', 1.2);
    end
    if q == 2
        frac = sf.power([1 end], 2);
        plot(0:N, frac(1)*C_CPR/C_CPR(1), 'k--', 0:N, frac(2)*C_TR/C_TR(1), 'r--');
    end
    xlim([0 max_lag]); ylim([0 0.5]); grid on;
    xlabel('Lag \Delta l'); ylabel('C(\Delta l)/C(0)');
    title(['Normalized autocovariance of ', titles{q}]);
end
legend([labels, {'theory CPR (scaled)', 'theory TR (scaled)'}], 'Location', 'northeast');

figure('Position', [100 560 1100 420]);
x = nu_TR/1e6; x(1) = 0.03; x(end) = 3000;   % CPR and TR without low-pass drawn at the ends
subplot(1, 2, 1);
yyaxis left;
errorbar(x, sf.abs(:, 1), se_abs(:, 1), 'o-'); hold on;
errorbar(x, sf.power(:, 1), se_pow(:, 1), 's--');
yline(gamma0_theory(1), ':', 'CPR theory'); yline(gamma0_theory(2), ':', 'TR theory');
ylabel('Shortening factor of the slow part');
yyaxis right;
plot(x, sf.abs(:, 2), 'o-', x, sf.power(:, 2), 's--');
ylabel('Fraction of slow part');
set(gca, 'XScale', 'log'); grid on; xlabel('\nu_{TR} [MHz] (left end: CPR, right end: TR without low-pass)');
legend('SF_{LF} |e|', 'SF_{LF} |e|^2', '', '', 'fraction |e|', 'fraction |e|^2', 'Location', 'southwest');
subplot(1, 2, 2);
yyaxis left;
plot(x, sf.abs(:, 3), 'o-', x, sf.power(:, 3), 's--');
ylabel('Total shortening factor');
yyaxis right;
plot(x, -10*log10(mean_power), 'o-', x, -10*log10(mean_theory*power_norm), 'k:');
ylabel('SNR of EEPN [dB]');
set(gca, 'XScale', 'log'); grid on; xlabel('\nu_{TR} [MHz]');
legend('SF_{tot} |e|', 'SF_{tot} |e|^2', 'SNR sim', 'SNR theory', 'Location', 'west');
