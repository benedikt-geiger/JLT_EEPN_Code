%PLOT_AWGN_COMBINATION_PDF PDF of the block-averaged error power: AWGN only, EEPN only, both.
%
%   Model of eq. awgn:superposition: block-averaged error power = block-averaged EEPN
%   distortion power (slow component, no data-induced white fluctuation) + block average
%   of |n_AWGN|^2, independent. Absolute error-power axis (unit symbol power).
%
%   Simulation (markers): disjoint blocks of B symbols.
%     EEPN : Wiener LO phase at symbol rate, CPR: sigma2_EEPN,l = variance of the phase over
%            the N_CD-sample window centred at l (calculate_EEPN_distortion_power_CPR),
%            averaged over the block (window covers all B+N_CD-1 phases of the block).
%     AWGN : (1/B) sum |n|^2, n ~ CN(0, sigma2_awgn)
%     both : sum of both, independent realizations
%   Theory (lines):
%     AWGN : Gamma(B, sigma2_awgn/B) = sigma2_awgn/(2B) chi2_{2B}
%     EEPN : generalized chi-square sum_i w_i chi2_1,i on the coarse grid (as in
%            export_satterthwaite_awgn_for_paper.m), w_i = sigma_ph^2 K_ds lambda'_i(B')
%     both : convolution (CF product, FFT inversion)
%
%   save_results = false: only display. true: write the PNG to the scratch folder.
%   Paper_Figures version (2026-11-27): EEPN_AWGN_PDF_DIR=<folder> writes the curves as CSV for the
%   tikz figure: awgn_pdf_theory.csv (Power,PDF_awgn,PDF_eepn,PDF_both) and
%   awgn_pdf_simulation_<kind>.csv (Power,PDF), kind = awgn, eepn, both; powers absolute (unit
%   symbol power), normalization constants in run_parameters.txt.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;
num_blocks = 15000;           % disjoint blocks of B symbols (about 70 s)
B = 50000;                    % block length in symbols
N_ds = 52;                    % coarse cfg.CD_memory (even)
seed = 1;

%% Configuration (Terrestrial, CPR, SNR of the preset)
cfg = system_config('Terrestrial', 'UseSNR', true);
cfg.oversampling_factor = 2;
cfg.compensation_order = 0;
cfg.num_transmission_symbols = 1;
cfg = init_parameter(cfg);

N = cfg.CD_memory;                         % paper: N
N_CD = N + 1;                              % paper: N_CD
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
sigma2_awgn = cfg.system_noise_power;      % 10^(-SNR/10) at unit symbol power
n_ds = N_ds + 1; K_ds = N_CD/n_ds; B_ds = max(1, round(B/K_ds));

%% Theory
A_ds = build_A_cpr(N_ds);
w = sigma2_ph*clean_eigs(K_ds*eig(build_B_block(A_ds, N_ds, B_ds)));
m_eepn = sum(w); v_eepn = 2*sum(w.^2);
m_exact = sigma2_ph*(N_CD^2 - 1)/(6*N_CD);
fprintf('N_CD = %d, sigma2_ph = %.4e, B = %d (coarse B'' = %d, K = %.3f)\n', N_CD, sigma2_ph, B, B_ds, K_ds);
fprintf('E{sigma2_EEPN} = %.5e (coarse grid), %.5e (exact CPR); sigma2_AWGN = %.5e\n', m_eepn, m_exact, sigma2_awgn);
fprintf('std EEPN block = %.3e, std AWGN block = %.3e\n', sqrt(v_eepn), sigma2_awgn/sqrt(B));

n_fft = 2^16;
logcf_eepn = @(t) sum_logcf_chi2(w, t);
logcf_awgn = @(t) -B*log(1 - 1i*(sigma2_awgn/B)*t);
x_lo = 0; x_hi = m_eepn + sigma2_awgn + 40*sqrt(v_eepn);
[x, pdf_eepn_th] = cf_pdf(logcf_eepn, x_lo, x_hi, n_fft);
[~, pdf_awgn_th] = cf_pdf(logcf_awgn, x_lo, x_hi, n_fft);
[~, pdf_both_th] = cf_pdf(@(t) logcf_eepn(t) + logcf_awgn(t), x_lo, x_hi, n_fft);
pdf_shift_th = interp1(x, pdf_eepn_th, x - sigma2_awgn, 'linear', 0);

%% Simulation
rng(seed);
tic;
e_eepn = zeros(num_blocks, 1); e_awgn = e_eepn;
sd_ph = sqrt(sigma2_ph);
L = B + N_CD - 1;
for k = 1:num_blocks
    phi = cumsum(sd_ph*randn(L, 1));                       % Wiener phase at symbol rate
    % CPR error power of every symbol of the block: window variance over N_CD phase samples
    cs1 = cumsum([0; phi]); cs2 = cumsum([0; phi.^2]);
    s1 = cs1(N_CD+1:end) - cs1(1:end-N_CD);
    s2 = cs2(N_CD+1:end) - cs2(1:end-N_CD);
    e_eepn(k) = mean(s2/N_CD - (s1/N_CD).^2);
    e_awgn(k) = mean((randn(B, 1).^2 + randn(B, 1).^2)*(sigma2_awgn/2));
end
e_both = e_eepn + circshift(e_awgn, 1);                   % independent realizations
t_sim = toc;
fprintf('Simulated %d blocks in %.1f s\n', num_blocks, t_sim);
fprintf('Mean: EEPN sim %.5e (th %.5e), AWGN sim %.5e (th %.5e), both sim %.5e (th %.5e)\n', ...
    mean(e_eepn), m_eepn, mean(e_awgn), sigma2_awgn, mean(e_both), m_eepn + sigma2_awgn);
fprintf('Std:  EEPN sim %.4e (th %.4e), AWGN sim %.4e (th %.4e), both sim %.4e (th %.4e)\n', ...
    std(e_eepn), sqrt(v_eepn), std(e_awgn), sigma2_awgn/sqrt(B), std(e_both), sqrt(v_eepn + sigma2_awgn^2/B));
x_sh = x - sigma2_awgn; %#ok<NASGU>
fprintf('Max |PDF_both - PDF_shifted| / max PDF_both = %.3f\n', max(abs(pdf_both_th - pdf_shift_th))/max(pdf_both_th));
fprintf('Tail check (P(both > q), theory vs sim):\n');
ccdf_both = flipud(cumsum(flipud(pdf_both_th)))*(x(2) - x(1));
for p = [1e-1 1e-2 1e-3]
    q = x(find(ccdf_both >= p, 1, 'last'));
    fprintf('  CCDF %.0e: q_th = %.5e, sim fraction above = %.4f (target %.0e)\n', p, q, mean(e_both > q), p);
end

%% Figure (one column, 3.5 in wide, logarithmic PDF axis)
cA = [0.00 0.45 0.74]; cE = [0.85 0.33 0.10]; cB = [0.20 0.20 0.20];
f = figure('Units', 'inches', 'Position', [1 1 3.5 2.6], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
data = {e_awgn, e_eepn, e_both};
cols = {cA, cE, cB};
pdfs = {pdf_awgn_th, pdf_eepn_th, pdf_both_th};
sds = [sigma2_awgn/sqrt(B), sqrt(v_eepn), sqrt(v_eepn + sigma2_awgn^2/B)];
h = gobjects(1, 3);
for i = 1:3
    bw = sds(i)/3;
    edges = floor(min(data{i})/bw)*bw : bw : max(data{i}) + bw;
    [cnt, edges] = histcounts(data{i}, edges, 'Normalization', 'pdf');
    ctr = (edges(1:end-1) + edges(2:end))/2;
    cnt(cnt == 0) = NaN;
    plot(ax, ctr, cnt, 'o', 'Color', cols{i}, 'MarkerSize', 3, 'LineStyle', 'none');
    plot(ax, x, pdfs{i}, '-', 'Color', cols{i}, 'LineWidth', 1.2);
    h(i) = plot(ax, NaN, NaN, '-o', 'Color', cols{i}, 'LineWidth', 1.2, 'MarkerSize', 3);   % legend entry
end
grid(ax, 'on'); box(ax, 'on'); set(ax, 'FontSize', 8, 'YScale', 'log');
xlim(ax, [0, 0.07]);
ymax = max([pdf_awgn_th; pdf_eepn_th; pdf_both_th]);
ylim(ax, [ymax*1e-7, ymax*30]);
xlabel(ax, 'Block-averaged error power');
ylabel(ax, 'PDF');
legend(ax, h, {'AWGN only', 'EEPN only', 'AWGN and EEPN'}, 'Location', 'northwest', 'FontSize', 7);   % lines: theory, markers: simulation (caption)

csv_dir = getenv('EEPN_AWGN_PDF_DIR');
if ~isempty(csv_dir)
    if ~isfolder(csv_dir), mkdir(csv_dir); end
    keep = max([pdf_awgn_th, pdf_eepn_th, pdf_both_th], [], 2) > ymax*1e-9;
    idx = find(keep); idx = idx(unique(round(linspace(1, numel(idx), 1500))));
    write_csv(fullfile(csv_dir, 'awgn_pdf_theory.csv'), 'Power,PDF_awgn,PDF_eepn,PDF_both', ...
        [x(idx), pdf_awgn_th(idx), pdf_eepn_th(idx), pdf_both_th(idx)]);
    kinds = {'awgn', 'eepn', 'both'};
    for i = 1:3
        bw = sds(i)/3;
        edges = floor(min(data{i})/bw)*bw : bw : max(data{i}) + bw;
        [cnt, edges] = histcounts(data{i}, edges, 'Normalization', 'pdf');
        ctr = (edges(1:end-1) + edges(2:end))/2;
        write_csv(fullfile(csv_dir, ['awgn_pdf_simulation_' kinds{i} '.csv']), 'Power,PDF', [ctr(cnt > 0).', cnt(cnt > 0).']);
    end
    fid = fopen(fullfile(csv_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'Code/Paper_Figures/plot_awgn_combination_pdf.m, %s\n', char(datetime('now')));
    fprintf(fid, 'Terrestrial, CPR, N_CD = %d, B = %d (coarse B'' = %d, N_ds = %d), %d blocks, seed %d\n', N_CD, B, B_ds, N_ds, num_blocks, seed);
    fprintf(fid, 'sigma2_ph = %.6g, sigma2_AWGN = %.6g (SNR of the preset)\n', sigma2_ph, sigma2_awgn);
    fprintf(fid, 'mean EEPN distortion power: CPR %.6g (exact), LO-PC %.6g (exact, sigma2_ph (N_CD^2-1)/(4 N_CD))\n', m_exact, sigma2_ph*(N_CD^2 - 1)/(4*N_CD));
    fclose(fid);
    fprintf('CSV written to %s\n', csv_dir);
end

if save_results
    out_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'eepn_jlt_scratch_awgn_pdf', 'figures');
    exportgraphics(f, fullfile(out_dir, 'EEPN_AWGN_PDF.png'), 'Resolution', 300);
    fprintf('Saved %s\n', fullfile(out_dir, 'EEPN_AWGN_PDF.png'));
end

%% Local functions
function write_csv(file, header, data)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', header);
    fprintf(fid, [repmat('%.8g,', 1, size(data, 2)-1) '%.8g\n'], data.');
    fclose(fid);
end

function lc = sum_logcf_chi2(w, t)
    lc = zeros(size(t));
    for i = 1:numel(w)
        lc = lc - 0.5*log(1 - 2i*w(i)*t);
    end
end

function [x, p] = cf_pdf(logcf, x0, x1, n)
%CF_PDF PDF on x = x0 + (0:n-1)*dx from the log characteristic function (FFT inversion).
    dx = (x1 - x0)/n;
    x = x0 + (0:n-1).'*dx;
    t = ((0:n-1).' - n/2)*(2*pi/(n*dx));
    g = exp(logcf(t) - 1i*t*x0);
    p = real((t(2) - t(1))/(2*pi)*((-1).^(0:n-1).').*fft(g));
    p = max(p, 0);
end

function mu = clean_eigs(mu)
    mu = mu(:);
    mu = mu(mu > 1e-10*max(mu));
end

function A = build_A_cpr(N)
    D = triu(ones(N+1, N));
    H = (eye(N+1) - ones(N+1)/(N+1))*D;
    A = (H.'*H)/(N + 1);
end

function B = build_B_block(A, N, L)
    B = zeros(N+L-1);
    for r = 0:L-1
        B(r+1:r+N, r+1:r+N) = B(r+1:r+N, r+1:r+N) + A;
    end
    B = B/L;
end
