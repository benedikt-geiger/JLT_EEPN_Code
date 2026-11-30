%EXPORT_SATTERTHWAITE_AWGN_FOR_PAPER Generalized chi-square vs. Satterthwaite (scaled
%chi-square) approximation of the block-averaged EEPN distortion power, without and with
%AWGN, exported as CSV for the new figure in Sec. sec:statistics:satterthwaite
%(eepn_jlt_shared, 07_simulation_results.tex).
%
%   Pure theory, no simulation (about 1 min). All powers in units of sigma_ph^2.
%
%   EEPN part: coarse-grid eigenvalues of the block matrix (as in export_satterthwaite_for_paper.m),
%     X = sum_i w_i chi2_1,i,  w_i = K_ds*lambda'_i(B'),  mean m = sum w, variance 2 sum w^2.
%   AWGN part: Y = (sigma2_awgn/(2B)) chi2_{2B} = Gamma(shape B, scale sigma2_awgn/B),
%     sigma2_awgn = s*m (s = AWGN-to-EEPN mean power ratio), independent of X.
%
%   Curves (PDF and CCDF over Power/mean of the plotted total):
%     exact      X (+ Y): characteristic-function product, i.e. the convolution of the PDFs,
%                inverted by FFT
%     satt_sum   Satterthwaite applied to the total: Gamma with the total mean and variance
%     satt_conv  Satterthwaite applied to X only (Gamma(Beff, m/Beff)), convolved with the exact Y
%     awgn       AWGN only with the same total mean and B samples: Gamma(B, mean/B)
%   s = 0 is EEPN only (satt_sum = satt_conv = Satterthwaite of X).
%
%   Paper_Figures version (2026-11-27): fourth case 'AF' = higher-order PC of order AF_order = 8
%   (least-squares polynomial fit on the coarse grid), block multiplier 0 = B' = 1 on the coarse
%   grid (approximates the EEPN distortion power of a single symbol), EEPN_SATT_AWGN_DIR sets the
%   output folder, and satt_beff.csv lists B_eff = m^2/v of every case and B.
%
%   Writes (only if save_results), to Tex_Code/data/blocklength/:
%     satt_awgn_<case>_B<mult>_s<s>.csv   PowerNorm,PDF_exact,CCDF_exact,PDF_satt_sum,CCDF_satt_sum,
%                                         PDF_satt_conv,CCDF_satt_conv,PDF_awgn,CCDF_awgn
%     satt_awgn_quantiles.csv              quantile errors per case, B, s, CCDF level
%     run_parameters_satt_awgn.txt

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;
if strcmp(getenv('EEPN_SATT_AWGN_SAVE'), '1')
    save_results = true;
end
preview_png = getenv('EEPN_SATT_AWGN_PREVIEW');   % optional path for a preview figure

%% Configuration
system_name = 'Terrestrial';
cfg = system_config(system_name);
cfg.oversampling_factor = 2;
cfg.compensation_order = 1;
cfg.num_transmission_symbols = 1;
cfg = init_parameter(cfg);

cases = {'LO', 'CPR', 'TR', 'AF'};
AF_order = 8;                               % compensation order P of the case 'AF'
B_multipliers = [0 0.25 1 2 4 8 16 32 64];  % block lengths in multiples of N_CD (0: B' = 1)
s_list = [0 1 10];                          % AWGN-to-EEPN mean power ratio (0: EEPN only)
N_ds = 52;                                  % coarse cfg.CD_memory (even), n_ds = N_ds + 1 phase samples
N_ds_main = N_ds; N_ds_AF = 208;            % coarse grid of LO/CPR/TR and of AF (P = 8)
ccdf_levels = [1e-3 1e-4 1e-6];
n_fft = 2^15;

N = cfg.CD_memory;                          % paper: N
N_CD = N + 1;                               % paper: N_CD
n_ds = N_ds + 1;
K_ds = N_CD/n_ds;
B_ds_list = max(round(B_multipliers*n_ds), 1);   % overwritten per case below
B_list = round(K_ds*B_ds_list);
data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Tex_Code', 'data', 'blocklength');
if ~isempty(getenv('EEPN_SATT_AWGN_DIR')), data_dir = getenv('EEPN_SATT_AWGN_DIR'); end
beff_rows = [];

fprintf('N_CD = %d, N_ds = %d, K_ds = %.4f, B = %s\n', N_CD, N_ds, K_ds, mat2str(B_list));

results = {};
qrows = [];
tic;
for c = 1:numel(cases)
    % Per case: coarse grid and block lengths. P = 8 needs a finer coarse grid (N_ds = 52 gives
    % B_eff = 8.75 instead of 9.89 for a single symbol, N_ds = 208 gives 9.81) and skips B = 64 N_CD.
    if strcmp(cases{c}, 'AF')
        N_ds = N_ds_AF; mults_c = B_multipliers(B_multipliers <= 16);
    else
        N_ds = N_ds_main; mults_c = B_multipliers;
    end
    n_ds = N_ds + 1; K_ds = N_CD/n_ds;
    B_ds_list = max(round(mults_c*n_ds), 1);
    B_list = round(K_ds*B_ds_list);
    A_ds = build_A(cases{c}, N_ds, AF_order);
    for j = 1:numel(B_list)
        B = B_list(j);
        w = clean_eigs(K_ds*eig(build_B_block(A_ds, N_ds, B_ds_list(j))));   % units of sigma_ph^2
        m = sum(w); v = 2*sum(w.^2);
        Beff = m^2/v;
        beff_rows = [beff_rows; c, mults_c(j), B, Beff]; %#ok<AGROW>
        for s = s_list
            sig2 = s*m;
            k1 = m + sig2;
            k2 = v + sig2^2/B;
            sd = sqrt(k2);
            x0 = max(0, k1 - 10*sd);
            x1 = k1 + 45*sqrt(v) + 10*sd;
            dx = (x1 - x0)/n_fft;
            x = x0 + (0:n_fft-1).'*dx;
            t = ((0:n_fft-1).' - n_fft/2)*(2*pi/(n_fft*dx));

            logcf_awgn = 0;
            if s > 0
                logcf_awgn = -B*log(1 - 1i*(sig2/B)*t);
            end
            logcf_x = zeros(size(t));
            for i = 1:numel(w)
                logcf_x = logcf_x - 0.5*log(1 - 2i*w(i)*t);
            end
            logcf_sattx = -Beff*log(1 - 1i*(m/Beff)*t);
            pdf_exact = cf_to_pdf(logcf_x + logcf_awgn, t, x0, dx);
            pdf_conv = cf_to_pdf(logcf_sattx + logcf_awgn, t, x0, dx);

            ks = k1^2/k2; th = k2/k1;           % Satterthwaite on the total
            pdf_sum = gamma_pdf(x, ks, th);
            ccdf_sum = gammainc(x/th, ks, 'upper');
            pdf_awgn = gamma_pdf(x, B, k1/B);
            ccdf_awgn = gammainc(x/(k1/B), B, 'upper');
            ccdf_exact = pdf_to_ccdf(pdf_exact, dx);
            ccdf_conv = pdf_to_ccdf(pdf_conv, dx);

            % checks: mass and mean of the FFT inversion
            mass = sum(pdf_exact)*dx; mean_num = sum(x.*pdf_exact)*dx;
            % quantiles (excess over the mean, relative error of the approximations)
            for p = ccdf_levels
                qe = interp_quantile(x, ccdf_exact, p);
                qs = interp_quantile(x, ccdf_sum, p);
                qc = interp_quantile(x, ccdf_conv, p);
                qrows = [qrows; c, B/N_CD, s, p, (qe - k1)/k1, (qs - qe)/(qe - k1), (qc - qe)/(qe - k1)]; %#ok<AGROW>
            end
            fprintf('%-4s B=%3d N_CD  s=%3g  Beff_X=%8.2f  Beff_total=%9.2f  mass=%.6f  mean err=%.2e\n', ...
                cases{c}, mults_c(j), s, Beff, ks, mass, mean_num/k1 - 1);

            keep = ccdf_exact > 1e-9 & ccdf_exact < 1 - 1e-9 | (x > k1 - 6*sd & x < k1);
            idx = find(keep);
            idx = idx(unique(round(linspace(1, numel(idx), 800))));
            results{end+1} = struct('case', cases{c}, 'mult', mults_c(j), 's', s, ...
                'data', [x(idx)/k1, pdf_exact(idx)*k1, ccdf_exact(idx), pdf_sum(idx)*k1, ccdf_sum(idx), ...
                         pdf_conv(idx)*k1, ccdf_conv(idx), pdf_awgn(idx)*k1, ccdf_awgn(idx)]); %#ok<SAGROW>
        end
    end
end
fprintf('Total: %.1f s\n', toc);

fprintf('\nRelative error of the tail excess (q_approx - q_exact)/(q_exact - mean), in %%\n');
fprintf('%-4s %6s %4s %8s %12s %10s %10s\n', 'case', 'B/NCD', 's', 'CCDF', 'excess/mean', 'satt_sum', 'satt_conv');
for r = 1:size(qrows, 1)
    fprintf('%-4s %6.0f %4g %8.0e %12.4f %10.1f %10.1f\n', cases{qrows(r, 1)}, qrows(r, 2), qrows(r, 3), ...
        qrows(r, 4), qrows(r, 5), 100*qrows(r, 6), 100*qrows(r, 7));
end

%% Preview (optional)
if ~isempty(preview_png)
    f = figure('Visible', 'off', 'Position', [100 100 1100 700]);
    sel = {'CPR', 'TR'};  % preview only
    for c = 1:2
        for k = 1:2
            subplot(2, 2, (c-1)*2 + k);
            s_show = [0 10]; s_show = s_show(k);
            hold on;
            cols = lines(numel(B_multipliers));
            for j = 1:numel(B_multipliers)
                R = results{cellfun(@(r) strcmp(r.case, sel{c}) && r.mult == B_multipliers(j) && r.s == s_show, results)};
                D = R.data;
                semilogy(D(:, 1), D(:, 3), '-', 'Color', cols(j, :), 'LineWidth', 1.2);
                semilogy(D(:, 1), D(:, 5), '--', 'Color', cols(j, :));
                if s_show > 0, semilogy(D(:, 1), D(:, 7), ':', 'Color', cols(j, :), 'LineWidth', 1.2); end
                semilogy(D(:, 1), D(:, 9), '-.', 'Color', 0.6*[1 1 1]);
            end
            set(gca, 'YScale', 'log'); ylim([1e-6 1]); grid on;
            title(sprintf('%s, s = %g (solid exact, dashed Satt. sum, dotted Satt. EEPN * AWGN)', sel{c}, s_show));
            xlabel('Power / mean'); ylabel('CCDF');
        end
    end
    exportgraphics(f, preview_png, 'Resolution', 110);
    fprintf('Preview written to %s\n', preview_png);
end

%% Export
if save_results
    for r = 1:numel(results)
        R = results{r};
        local_write_csv(fullfile(data_dir, sprintf('satt_awgn_%s_B%g_s%g.csv', R.case, R.mult, R.s)), ...
            'PowerNorm,PDF_exact,CCDF_exact,PDF_satt_sum,CCDF_satt_sum,PDF_satt_conv,CCDF_satt_conv,PDF_awgn,CCDF_awgn', R.data);
    end
    local_write_csv(fullfile(data_dir, 'satt_beff.csv'), 'Case,B_over_NCD,B,Beff', beff_rows);
    local_write_csv(fullfile(data_dir, 'satt_awgn_quantiles.csv'), ...
        'Case,B_over_NCD,s,CCDF,ExcessOverMean,RelErrExcess_satt_sum,RelErrExcess_satt_conv', qrows);
    fid = fopen(fullfile(data_dir, 'run_parameters_satt_awgn.txt'), 'w');
    fprintf(fid, 'script = Code/Paper_Figures/export_satterthwaite_awgn_for_paper.m (cases LO, CPR, TR, AF with P = %d)\n', AF_order);
    fprintf(fid, 'date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'system = %s, N_CD = %d, N_ds = %d, K_ds = %.6f, B = %s (B/N_CD = %s), s = %s, n_fft = %d\n', ...
        system_name, N_CD, N_ds_main, N_CD/(N_ds_main+1), mat2str(round(N_CD/(N_ds_main+1)*max(round(B_multipliers*(N_ds_main+1)),1))), mat2str(B_multipliers), mat2str(s_list), n_fft);
    fprintf(fid, 'case AF (P = %d): N_ds = %d, K_ds = %.6f, B/N_CD up to 16\n', AF_order, N_ds_AF, N_CD/(N_ds_AF+1));
    fprintf(fid, 'Case 1/2/3/4 = LO/CPR/TR/AF; B_over_NCD = 0: B'' = 1 (single symbol); PowerNorm = Power/(mean EEPN + s*mean EEPN); PDFs scaled to PowerNorm\n');
    fclose(fid);
    fprintf('Exported to %s\n', data_dir);
else
    fprintf('\nsave_results = false: nothing written (set EEPN_SATT_AWGN_SAVE=1 to export).\n');
end

%% Local functions
function p = cf_to_pdf(logcf, t, x0, dx)
%CF_TO_PDF PDF on x = x0 + (0:n-1)*dx from the log characteristic function on the FFT grid t.
    n = numel(t);
    g = exp(logcf - 1i*t*x0);
    p = real((t(2) - t(1))/(2*pi)*((-1).^(0:n-1).').*fft(g));
    p = max(p, 0);
end

function c = pdf_to_ccdf(p, dx)
    c = flipud(cumsum(flipud(p)))*dx;
    c = min(c/c(1), 1);
end

function p = gamma_pdf(x, k, th)
    p = zeros(size(x));
    pos = x > 0;
    p(pos) = exp((k-1)*log(x(pos)) - x(pos)/th - gammaln(k) - k*log(th));
end

function q = interp_quantile(x, ccdf, p)
    i = find(ccdf >= p, 1, 'last');
    if isempty(i) || i == numel(x), q = nan; return; end
    q = x(i) + (x(i+1) - x(i))*(log(ccdf(i)) - log(p))/(log(ccdf(i)) - log(ccdf(i+1)));
end

function mu = clean_eigs(mu)
    mu = mu(:);
    mu = mu(mu > 1e-10*max(mu));
end

function A = build_A(kind, N, P)
%BUILD_A Gram matrix A = H'*H/(N+1) on a window with N increments (as in export_satterthwaite_for_paper.m).
    D = triu(ones(N+1, N));
    switch kind
        case 'LO'
            Mh = N/2;
            D_M = triu(ones(Mh));
            H = [D_M, zeros(Mh); zeros(1, N); zeros(Mh), -D_M.'];
        case 'CPR'
            H = (eye(N+1) - ones(N+1)/(N+1)) * D;
        case 'TR'
            u = (0:N).'/N;
            V = u.^(0:1);
            H = (eye(N+1) - V*((V.'*V)\V.')) * D;
        case 'AF'
            u = (0:N).'/N - 0.5;
            [Q, ~] = qr(u.^(0:P), 0);              % orthonormal basis of the polynomials of degree <= P
            H = (eye(N+1) - Q*Q.') * D;
        otherwise
            error('Unknown case %s', kind);
    end
    A = (H.' * H)/(N + 1);
end

function B = build_B_block(A, N, L)
    B = zeros(N+L-1);
    for r = 0:L-1
        B(r+1:r+N, r+1:r+N) = B(r+1:r+N, r+1:r+N) + A;
    end
    B = B/L;
end

function local_write_csv(path, header, data)
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', header);
    format = [repmat('%.10g,', 1, size(data, 2)-1), '%.10g\n'];
    fprintf(fid, format, data.');
    fclose(fid);
end
