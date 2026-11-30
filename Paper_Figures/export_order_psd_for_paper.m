%EXPORT_ORDER_PSD_FOR_PAPER PSDs of the FDPE components of order p, simulation
%and theory, as CSV for Tex_Code/tikz/order_psd.tex (Sec. III of the paper).
%
%   Order p >= 1: orthogonal coefficient z_{l,p} = N_CD^(-1/2) sum_k psi_p(k) phi_{l+k}
%   of the LO phase over the CD window (psi_p: polynomials orthonormal on
%   k = -M..M, Tex_Code/notation.tex). Its square is the contribution of order
%   p to the instantaneous EEPN power, sigma2^(P)_EEPN,l = sum_{p>P} z_{l,p}^2.
%   z_{l,1} is the timing jitter of compare_timing_jitter_PSD.m up to a constant.
%   Order 0 (what CPR tracks): the window mean of phi, which contains the LO
%   random walk; its PSD is the generalized PSD of phi times the squared
%   Dirichlet kernel and is exported as theory only. The LO phase-noise PSD
%   S_phi(nu) is exported as a reference.
%   Theory: exact discrete PSDs, S(nu) = T_sym sum_d C(d) cos(2 pi nu T_sym d),
%   with C the covariance of z_{l,p} (finite filter of the increments). For
%   N_CD -> inf, S_{z_p}(nu) = (2p+1) j_p(pi nu tau_CD)^2 S_phi(nu); derivation
%   in Code/Derivations/error_psd_closed_forms.tex, Sec. 2.
%   Normalization (universal, independent of the system): frequency nu*tau_CD
%   with tau_CD = N_CD T_sym, PSD S(nu)/(Delta_nu tau_CD^2). The ratios between
%   the orders are kept, i.e. the curves are NOT normalized individually.
%
%   Output (only if save_results): Tex_Code/data/order_psd/
%     order<p>_theory.csv, order<p>_simulation.csv   NormFrequency,NormPSD
%     common_phase_theory.csv, lo_phase_noise_theory.csv
%     run_parameters.txt
%   Runtime ~6 min (mostly pwelch). The environment variable EEPN_ORDER_PSD_SAVE=1 sets
%   save_results without editing the file.

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk (CSV in Tex_Code/data/order_psd/)? Default false: a plain run
% only computes, prints and plots. Set to true deliberately for a (re-)export.
save_results = false;
if strcmp(getenv('EEPN_ORDER_PSD_SAVE'), '1')
    save_results = true;
end

rng(1);

%% System configuration (normalized results do not depend on it up to O(1/N_CD^2))
system_name = 'Terrestrial';
cfg = system_config(system_name);
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 1e3;         % only sizes cfg.f in init_parameter; not used here
cfg = init_parameter(cfg);

orders = [1 2 3 4 5 10];                    % exported orders p >= 1
num_runs = 6;                               % independent LO phase paths
num_symbols = 8e6;                          % symbols per path

N = cfg.CD_memory;                          % Paper N
N_CD = N + 1;                               % Paper N_CD
M = N/2;
R_sym = cfg.symbol_rate;
T_sym = 1/R_sym;
tau_CD = N_CD*T_sym;
sigma2_ph = 2*pi*cfg.linewidth*T_sym;
y_norm = cfg.linewidth*tau_CD^2;            % PSD normalization Delta_nu*tau_CD^2
discard = 2*N;

x_th = logspace(log10(0.03), log10(10), 1500).';   % nu*tau_CD for the theory curves (plotted range; more points exceed TeX's memory)
nu_th = x_th/tau_CD;
L_seg = 32*N_CD; nfft = 2^nextpow2(2*L_seg);
win = hann(L_seg, 'periodic');
nu_w = (0:nfft/2).'*R_sym/nfft;
edges = logspace(log10(0.03), log10(10), 300);     % log bins for the simulated curves

fprintf('%s: N_CD = %d, 1/tau_CD = %.2f MHz\n', system_name, N_CD, 1e-6/tau_CD);

%% Theory
Q = orthonormal_polynomials(M, max(orders));
S_th = zeros(numel(x_th), numel(orders));
acf = zeros(N+1, numel(orders));
for i = 1:numel(orders)
    p = orders(i);
    b = cumsum(Q(:, p+1)/sqrt(N_CD));       % increment filter (the last entry is 0)
    acf(:, i) = sigma2_ph*autocorrelation(b(1:end-1), N);
    S_th(:, i) = psd_at(acf(:, i), nu_th, T_sym);
end
S_phi = sigma2_ph*T_sym./(4*sin(pi*nu_th*T_sym).^2);
dirichlet = sin(pi*nu_th*N_CD*T_sym)./(N_CD*sin(pi*nu_th*T_sym));
S_common = dirichlet.^2.*S_phi;             % window mean of phi (CPR, order 0)

%% Simulation (model level: LO phase only)
tic;
S_sim_w = zeros(nfft/2+1, numel(orders));
var_sim = zeros(1, numel(orders));
for r = 1:num_runs
    Rx_phi = cumsum(sqrt(cfg.sigma2_LO)*randn(num_symbols*cfg.oversampling_factor, 1)) + 2*pi*rand(1);
    phi = Rx_phi(1:cfg.oversampling_factor:end);
    clear Rx_phi
    for i = 1:numel(orders)
        z = fftfilt(flipud(Q(:, orders(i)+1))/sqrt(N_CD), phi);
        z = z(N_CD+discard:end-discard);
        var_sim(i) = var_sim(i) + var(z)/num_runs;
        P = pwelch(z - mean(z), win, L_seg/2, nfft, R_sym, 'twosided');
        S_sim_w(:, i) = S_sim_w(:, i) + P(1:nfft/2+1)/num_runs;
    end
end
fprintf('Simulation (%d x %.0e symbols): %.1f s\n', num_runs, num_symbols, toc);

% Log-bin averages of the Welch estimate (below ~0.1/tau_CD a bin holds a single Welch bin)
x_w = nu_w*tau_CD;
x_sim = sqrt(edges(1:end-1).*edges(2:end)).';
S_sim = nan(numel(x_sim), numel(orders));
for b = 1:numel(x_sim)
    m = x_w >= edges(b) & x_w < edges(b+1);
    if any(m)
        S_sim(b, :) = mean(S_sim_w(m, :), 1);
    end
end
keep = ~isnan(S_sim(:, 1));
x_sim = x_sim(keep); S_sim = S_sim(keep, :);

%% Key numbers
fprintf('\n%-6s %12s %12s %10s %12s %12s %12s\n', 'Order', 'var sim/th', 'share LO-PC', 'peak', 'first null', '90 % below', '99 % below');
mean_LO = sigma2_ph*(N_CD^2 - 1)/(4*N_CD);
x_fine = linspace(1e-4, 400, 4e6); a = pi*x_fine;
for i = 1:numel(orders)
    p = orders(i);
    jp = sqrt(pi./(2*a)).*besselj(p + 0.5, a);
    sh = (2*p+1)*jp.^2./a.^2;                % continuum shape for the power fractions
    F = cumtrapz(x_fine, sh); F = F/F(end);
    [~, i_pk] = max(S_th(:, i));
    i0 = find(jp(2:end).*jp(1:end-1) < 0, 1) + 1;
    fprintf('%-6d %12.3f %11.2f%% %10.2f %12.2f %12.2f %12.2f\n', p, var_sim(i)/acf(1, i), 100*acf(1, i)/mean_LO, ...
        x_th(i_pk), x_fine(i0), x_fine(find(F >= 0.9, 1)), x_fine(find(F >= 0.99, 1)));
end
fprintf('(frequencies in units of 1/tau_CD; share = E{z_p^2}/E{sigma2_EEPN,LO-PC})\n');

%% Preview
figure('Name', 'Order PSD (paper)'); hold on;
c = lines(numel(orders));
for i = 1:numel(orders)
    plot(x_sim, S_sim(:, i)/y_norm, 'Color', [c(i, :) 0.5], 'LineWidth', 1);
    plot(x_th, S_th(:, i)/y_norm, '--', 'Color', 0.6*c(i, :), 'LineWidth', 1);
end
plot(x_th, S_common/y_norm, 'k-', x_th, S_phi/y_norm, 'k:', 'LineWidth', 1);
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on; xlim([0.03 30]); ylim([1e-9 10]);
xlabel('\nu\tau_{CD}'); ylabel('S/(\Delta\nu\tau_{CD}^2)');

%% Export
if save_results
    out_dir = fullfile('..', '..', 'Tex_Code', 'data', 'order_psd');
    if ~isfolder(out_dir), mkdir(out_dir); end
    for i = 1:numel(orders)
        write_curve(fullfile(out_dir, sprintf('order%d_theory.csv', orders(i))), x_th, S_th(:, i)/y_norm);
        write_curve(fullfile(out_dir, sprintf('order%d_simulation.csv', orders(i))), x_sim, S_sim(:, i)/y_norm);
    end
    write_curve(fullfile(out_dir, 'common_phase_theory.csv'), x_th, S_common/y_norm);
    write_curve(fullfile(out_dir, 'lo_phase_noise_theory.csv'), x_th, S_phi/y_norm);
    fid = fopen(fullfile(out_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'Written by Code/experiments/export_order_psd_for_paper.m on %s\n', char(datetime('now')));
    fprintf(fid, 'system = %s, N_CD = %d, R_sym = %g Bd, linewidth = %g Hz, tau_CD = N_CD/R_sym = %.4g s\n', ...
        system_name, N_CD, R_sym, cfg.linewidth, tau_CD);
    fprintf(fid, 'NormFrequency = nu*tau_CD, NormPSD = S(nu)/(linewidth*tau_CD^2), two-sided PSD per Hz\n');
    fprintf(fid, 'theory: exact discrete; simulation: %d LO phase paths x %g symbols, Welch (Hann, %d samples, 50%% overlap), log-bin averaged, seed rng(1)\n', ...
        num_runs, num_symbols, L_seg);
    fclose(fid);
    fprintf('Written to %s\n', out_dir);
else
    fprintf('save_results = false: nothing written.\n');
end

%% Local functions
function Q = orthonormal_polynomials(M, P)
%ORTHONORMAL_POLYNOMIALS psi_p(k), k = -M..M, p = 0..P (QR of Legendre polynomials).
    t = (-M:M).'/M;
    L = zeros(2*M+1, P+1);
    L(:, 1) = 1;
    L(:, 2) = t;
    for r = 2:P
        L(:, r+1) = ((2*r-1)*t.*L(:, r) - (r-1)*L(:, r-1))/r;
    end
    [Q, ~] = qr(L, 0);
    Q = Q.*sign(sum(Q.*L, 1));
end

function c = autocorrelation(b, max_lag)
%AUTOCORRELATION sum_j b_j b_{j+d}, d = 0..max_lag.
    B = fft(b, 2^nextpow2(2*numel(b)));
    c = real(ifft(abs(B).^2));
    c = c(1:max_lag+1);
end

function S = psd_at(c, nu, T_sym)
%PSD_AT Two-sided PSD per Hz from the covariance c(d), d = 0..N (zero beyond).
    d = 1:numel(c)-1;
    S = zeros(size(nu));
    for i0 = 1:500:numel(nu)
        i = i0:min(i0+499, numel(nu));
        S(i) = T_sym*(c(1) + 2*cos(2*pi*nu(i)*T_sym*d)*c(2:end));
    end
end

function write_curve(file, x, y)
%WRITE_CURVE CSV with header NormFrequency,NormPSD.
    fid = fopen(file, 'w');
    fprintf(fid, 'NormFrequency,NormPSD\n');
    fprintf(fid, '%.6g,%.6g\n', [x(:).'; y(:).']);
    fclose(fid);
end
