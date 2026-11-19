%COMPARE_ERROR_POWER_COMPOUND Distribution of the per-symbol error power
%|e_l|^2 (paper: e_l = y_l - x_l) for probabilistically shaped 64QAM.
%
%   Paper Sec. V-C: for Gaussian symbols, e_l given the phase is CN(0, sigma2_l),
%   so |e_l|^2 follows the compound distribution
%       Pr{|e_l|^2 > z} = E{ exp(-z / sigma2_EEPN,l) }.
%   This script compares, for LO-PC, CPR (P=0), TR (P=1) and AF (P=10):
%     - full-chain simulation with Maxwell-Boltzmann shaped 64QAM (thick solid),
%     - full-chain simulation with uniform 64QAM (dashed),
%     - compound theory from the generalized chi-square distribution of
%       sigma2_EEPN,l (thin solid, eigenvalues of calculate_theoretical_*),
%     - AWGN with the same mean power E{sigma2_EEPN,l} (dotted).
%   Color = scheme, line style = curve type; absolute error power on a log axis.
%
%   Mapping: cfg.compensation_order = P, cfg.CD_memory+1 = N_CD.
%   Writes nothing unless save_results = true (then only the PNG).

clear; close all;
addpath('..'); addpath('../configs');
rng(11);

save_results = false;                        % true: export the PNG to png_path
png_path = fullfile(tempdir, 'compare_error_power_compound.png');

%% System configuration
cfg = system_config('Terrestrial');          % noise-free (cfg.snr = 1300 dB): isolates EEPN
cfg.mod_order = 64;
cfg.oversampling_factor = 2;
cfg.RRC_roll_off = 0.01;
cfg.RRC_span = 200;
cfg.num_transmission_symbols = 1e6;
entropy_target = 5;                          % bit per 2D symbol of the shaped 64QAM

cfg.CPR_window_length = 500;
cfg.CPR_mode = 'phase_based';
cfg.compensation_order = 10;
cfg.compensation_filter_taps = 60;
cfg.compensation_block_length = 1000;
cfg.compensation_block_overlap = 0.95;
cfg.timing_recovery_mode = 'phase_based';
cfg.timing_recovery_data_aided_algorithm = 'xcorr_fft';
cfg.timing_recovery_akf_length = 30;
cfg.timing_recovery_xcorr_block_length = 450;
cfg.full_compensation_mode = 'phase_based';
cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';
cfg.full_compensation_akf_length = 50;
cfg = init_parameter(cfg);
discard_n = max(2*cfg.CD_memory, cfg.compensation_block_length);
cut = @(x) x(discard_n+1:end-discard_n);

%% Shaped 64QAM (Maxwell-Boltzmann)
const = qammod((0:cfg.mod_order-1).', cfg.mod_order);
mb = @(nu) exp(-nu*abs(const).^2)/sum(exp(-nu*abs(const).^2));
H = @(p) -sum(p.*log2(p));
nu = fzero(@(nu) H(mb(nu)) - entropy_target, [0 1]);
p = mb(nu);
const = const/sqrt(sum(p.*abs(const).^2));   % unit average power
idx = discretize(rand(cfg.num_transmission_symbols, 1), [0; cumsum(p)]);
fprintf('MB-64QAM: nu = %.4f, entropy = %.3f bit, E|x|^4 = %.3f (Gauss: 2)\n', ...
    nu, H(p), sum(p.*abs(const).^4));

%% Full chain, shaped symbols
tic;
cfg.Tx_symbols = const(idx);
[Rx, Tx, Rx_phi, Rx_up] = generate_received_symbols(cfg);
names = {'LO-PC', 'CPR ($P=0$)', 'TR ($P=1$)', sprintf('AF ($P=%d$)', cfg.compensation_order)};
e = cell(1, 4);
e{1} = LO_phase_cancellation(Rx, Rx_phi, cfg) - Tx;
e{2} = CPR(Rx, Tx, Rx_phi, cfg) - Tx;
e{3} = timing_recovery(Rx, Rx_up, Tx, Rx_phi, cfg) - Tx;
e{4} = full_compensation(Rx, Tx, Rx_phi, cfg) - Tx;
fprintf('Shaped chain: %.1f s\n', toc);

%% Full chain, uniform 64QAM (same phase-noise statistics, new realization)
tic;
cfg.Tx_symbols = [];
[Rx, Tx, Rx_phi, Rx_up] = generate_received_symbols(cfg);
e_unif = cell(1, 4);
e_unif{1} = LO_phase_cancellation(Rx, Rx_phi, cfg) - Tx;
e_unif{2} = CPR(Rx, Tx, Rx_phi, cfg) - Tx;
e_unif{3} = timing_recovery(Rx, Rx_up, Tx, Rx_phi, cfg) - Tx;
e_unif{4} = full_compensation(Rx, Tx, Rx_phi, cfg) - Tx;
fprintf('Uniform chain: %.1f s\n', toc);

%% Theory: eigenvalues, mean, compound CCDF (absolute error power)
lambda = {calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg), ...
          calculate_theoretical_eigenvalues_CPR(cfg), ...
          calculate_theoretical_eigenvalues_compensation(cfg, 1), ...
          calculate_theoretical_eigenvalues_compensation(cfg, cfg.compensation_order)};
x = logspace(-5, 1, 400);                    % threshold on |e_l|^2
ccdf_theory = zeros(4, numel(x));
ccdf_sim = zeros(4, numel(x));
ccdf_unif = zeros(4, numel(x));
ccdf_awgn = zeros(4, numel(x));
mean_theory = zeros(1, 4);
for c = 1:4
    mean_theory(c) = calculate_theoretical_moments(lambda{c}, cfg);
    ccdf_theory(c, :) = compound_ccdf(x/mean_theory(c), lambda{c}, mean_theory(c), cfg);
    ccdf_awgn(c, :) = exp(-x/mean_theory(c));          % AWGN with the same mean power
    e2 = cut(abs(e{c}).^2);
    e2u = cut(abs(e_unif{c}).^2);
    fprintf('%-14s mean|e|^2 / E{sigma2}: MB %.3f, uniform %.3f\n', names{c}, ...
        mean(e2)/mean_theory(c), mean(e2u)/mean_theory(c));
    ccdf_sim(c, :) = mean(e2 > x, 1);
    ccdf_unif(c, :) = mean(e2u > x, 1);
end

%% Plot: color = scheme, line style = curve type
cols = [0.80 0.15 0.15; 0.20 0.45 0.75; 0.30 0.65 0.25; 0.55 0.30 0.65];
fig = figure('Position', [100 100 640 480]); hold on;
for c = 1:4
    ok = ccdf_sim(c, :) > 0;
    plot(x(ok), ccdf_sim(c, ok), '-', 'Color', [cols(c, :) 0.35], 'LineWidth', 5);
    ok = ccdf_unif(c, :) > 0;
    plot(x(ok), ccdf_unif(c, ok), '--', 'Color', cols(c, :), 'LineWidth', 1.3);
    plot(x, ccdf_theory(c, :), '-', 'Color', cols(c, :), 'LineWidth', 1.1);
    plot(x, ccdf_awgn(c, :), ':', 'Color', cols(c, :), 'LineWidth', 1.6);
end
hc = gobjects(1, 4);
for c = 1:4
    hc(c) = plot(nan, nan, '-', 'Color', cols(c, :), 'LineWidth', 2);
end
gray = [0.3 0.3 0.3];
hs = [plot(nan, nan, '-', 'Color', [gray 0.35], 'LineWidth', 5), ...
      plot(nan, nan, '--', 'Color', gray, 'LineWidth', 1.3), ...
      plot(nan, nan, '-', 'Color', gray, 'LineWidth', 1.1), ...
      plot(nan, nan, ':', 'Color', gray, 'LineWidth', 1.6)];
set(gca, 'XScale', 'log', 'YScale', 'log'); ylim([1e-5 1]); xlim([1e-4 3]); grid on; box on;
xlabel('Error power $|e_\ell|^2$', 'Interpreter', 'latex');
ylabel('CCDF', 'Interpreter', 'latex');
legend([hc, hs], [names, {'Simulation, MB-64QAM', 'Simulation, uniform 64QAM', ...
    'Compound theory', 'AWGN, same power'}], 'Interpreter', 'latex', ...
    'Location', 'southwest', 'NumColumns', 2);
title(sprintf('Terrestrial, $N_{\\mathrm{CD}}=%d$, %g symbols', cfg.CD_memory+1, ...
    cfg.num_transmission_symbols), 'Interpreter', 'latex');
if save_results
    exportgraphics(fig, png_path, 'Resolution', 150);
end

%% Local functions
function P = compound_ccdf(z, lambda, mu, cfg)
%COMPOUND_CCDF Pr{|e|^2 > z mu} = E{exp(-z mu / S)}, S generalized chi-square.
%   Integration by parts: E{exp(-x/S)} = 1 - int_0^inf F_S(s) x/s^2 exp(-x/s) ds,
%   evaluated on a logarithmic grid in s; F_S from the saddlepoint CCDF.
    s = mu*logspace(-3, log10(30), 600);
    F = zeros(size(s));
    for k = 1:numel(s)
        try
            F(k) = 1 - calculate_theoretical_ccdf(s(k), lambda, cfg);
        catch
            F(k) = double(k > numel(s)/2);   % saddlepoint failure only far in the tails
        end
    end
    F = min(max(F, 0), 1);
    P = zeros(size(z));
    for k = 1:numel(z)
        x = z(k)*mu;
        g = F.*(x./s).*exp(-x./s);           % integrand in d(log s)
        P(k) = 1 - trapz(log(s), g) - (1 - exp(-x/s(end)));   % F = 1 beyond s(end)
    end
    P(1) = 1;
end
