%EXPORT_SATTERTHWAITE_AWGN_FOR_PAPER Generalized chi-square vs. Satterthwaite (scaled chi-square)
%approximation of the block-averaged EEPN distortion power, without and with AWGN (fig:block:satt,
%fig:block:satt_awgn). Pure theory; all powers in units of sigma_ph^2.
%
%   EEPN part X = sum_i w_i chi2_1 with the coarse-grid eigenvalues of the block matrix, AWGN part
%   Gamma(B, s*E{X}/B) with the AWGN-to-EEPN mean power ratio s. eepn.dist.satterthwaite_comparison
%   gives the exact curve and the approximations satt_sum, satt_conv and AWGN only.
%
%   Export: satt_awgn_<case>_B<mult>_s<s>.csv (PowerNorm = power/total mean; PDF and CCDF of
%   exact, satt_sum, satt_conv, awgn), satt_beff.csv, satt_awgn_quantiles.csv, run_info_<script>.json.
%   The CPR curves without AWGN also contain CCDF_satt175, the approximation drawn in fig:block:satt with
%   B_eff(B) = 7/4*B/N_CD for B >> N_CD (paper eq. satterthwaite:beff_long, Tab. V).

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = eepn.io.export_folder('blocklength');

schemes = {'LOPC', 'CPR', 'TR', 'AF8'};     % paper Tab. II; AF<P> = compensation of order P
B_multipliers = [0 0.25 1 2 4 8 16 32 64];  % block length B in multiples of N_CD (0: B' = 1, a single symbol)
AF_max_multiplier = 16;                     % orders P >= 2: block lengths up to 16 N_CD
N_coarse = 52;                              % coarse grid: N' = 52 increments, N'_CD = 53 samples
awgn_ratios = [0 1 10];                     % s = AWGN-to-EEPN mean power ratio (0: EEPN only)
ccdf_levels = [1e-3 1e-4 1e-6];             % levels of the quantile comparison
n_fft = 2^15;                               % points of the FFT inversion
num_export_points = 800;

cfg = system_config('Terrestrial');
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 1;           % only sizes cfg in init_parameter
cfg = init_parameter(cfg);
N_CD = cfg.CD_memory + 1;

%% Theory
curves = {};
beff_rows = [];
quantile_rows = [];
for c = 1:numel(schemes)
    if eepn.theory.compensation_order(schemes{c}) >= 2
        multipliers = B_multipliers(B_multipliers <= AF_max_multiplier);
    else
        multipliers = B_multipliers;
    end
    A_coarse = eepn.theory.gram_matrix(schemes{c}, N_coarse);
    K = N_CD/(N_coarse + 1);                % spectral scale factor N_CD/N'_CD

    for j = 1:numel(multipliers)
        B_coarse = max(round(multipliers(j)*(N_coarse + 1)), 1);
        B = round(K*B_coarse);
        w = eepn.theory.block_eigenvalues(A_coarse, K, B_coarse);
        beff_rows(end+1, :) = [c, multipliers(j), B, sum(w)^2/(2*sum(w.^2))]; %#ok<SAGROW>

        for s = awgn_ratios
            cmp = eepn.dist.satterthwaite_comparison(w, s, B, n_fft);
            m = cmp.mean_power;
            % Relative error of the approximated tail excess (q_approx - q_exact)/(q_exact - mean).
            for level = ccdf_levels
                q_exact = eepn.dist.quantile_from_ccdf(cmp.x, cmp.ccdf_exact, level);
                q_satt_sum = eepn.dist.quantile_from_ccdf(cmp.x, cmp.ccdf_satt_sum, level);
                q_satt_conv = eepn.dist.quantile_from_ccdf(cmp.x, cmp.ccdf_satt_conv, level);
                quantile_rows(end+1, :) = [c, B/N_CD, s, level, (q_exact - m)/m, ...
                    (q_satt_sum - q_exact)/(q_exact - m), (q_satt_conv - q_exact)/(q_exact - m)]; %#ok<SAGROW>
            end

            % Export grid: the CCDF down to 1e-9 and the rising flank below the mean.
            keep = find(cmp.ccdf_exact > 1e-9 & cmp.ccdf_exact < 1 - 1e-9 ...
                        | (cmp.x > m - 6*cmp.std_power & cmp.x < m));
            keep = keep(unique(round(linspace(1, numel(keep), num_export_points))));
            curve_table = [cmp.x(keep)/m, cmp.pdf_exact(keep)*m, cmp.ccdf_exact(keep), ...
                           cmp.pdf_satt_sum(keep)*m, cmp.ccdf_satt_sum(keep), ...
                           cmp.pdf_satt_conv(keep)*m, cmp.ccdf_satt_conv(keep), ...
                           cmp.pdf_awgn(keep)*m, cmp.ccdf_awgn(keep)];
            if strcmp(schemes{c}, 'CPR') && s == 0 && multipliers(j) >= 1
                B_eff_long = 7/4*multipliers(j);
                curve_table(:, end+1) = gammainc(B_eff_long*curve_table(:, 1), B_eff_long, 'upper'); %#ok<SAGROW>
            end
            curves(end+1, :) = {schemes{c}, multipliers(j), s, curve_table}; %#ok<SAGROW>
        end
    end
end
single_symbol = beff_rows(:, 2) == 0;
fprintf('B_eff of a single symbol (%s): %s\n', strjoin(schemes, ', '), mat2str(beff_rows(single_symbol, 4).', 3));

%% Quick look (paper figures: CCDF_Satterthwaite.png, CCDF_Satterthwaite_AWGN.png)
figure;
shown_cases = {'CPR', 'TR'};
shown_ratios = [0 10];
for a = 1:2
    for b = 1:2
        subplot(2, 2, 2*(a - 1) + b); hold on;
        rows = find(strcmp(curves(:, 1), shown_cases{a}) & [curves{:, 3}].' == shown_ratios(b));
        for r = rows.'
            curve_table = curves{r, 4};
            plot(curve_table(:, 1), curve_table(:, 3), '-');      % exact
            plot(curve_table(:, 1), curve_table(:, 5), '--');     % Satterthwaite on the total
        end
        set(gca, 'YScale', 'log'); ylim([1e-6 1]); grid on;
        xlabel('Power / mean'); ylabel('CCDF');
        title(sprintf('%s, s = %g (solid: exact, dashed: Satterthwaite)', shown_cases{a}, shown_ratios(b)));
    end
end

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    for r = 1:size(curves, 1)
        file_name = sprintf('satt_awgn_%s_B%g_s%g.csv', curves{r, 1}, curves{r, 2}, curves{r, 3});
        header = 'PowerNorm,PDF_exact,CCDF_exact,PDF_satt_sum,CCDF_satt_sum,PDF_satt_conv,CCDF_satt_conv,PDF_awgn,CCDF_awgn';
        if size(curves{r, 4}, 2) == 10
            header = [header ',CCDF_satt175']; %#ok<AGROW>
        end
        eepn.io.write_csv(fullfile(out_dir, file_name), header, curves{r, 4});
        written_files{end+1} = file_name; %#ok<SAGROW>
    end
    eepn.io.write_csv(fullfile(out_dir, 'satt_beff.csv'), 'Case,B_over_NCD,B,Beff', beff_rows);
    eepn.io.write_csv(fullfile(out_dir, 'satt_awgn_quantiles.csv'), ...
        'Case,B_over_NCD,s,CCDF,ExcessOverMean,RelErrExcess_satt_sum,RelErrExcess_satt_conv', quantile_rows);
    written_files = [written_files, {'satt_beff.csv', 'satt_awgn_quantiles.csv'}];
    parameters = struct('schemes', {schemes}, 'case_numbers_in_csv', 'index into schemes', ...
        'B_multipliers', B_multipliers, 'AF_max_multiplier', AF_max_multiplier, ...
        'N_coarse', N_coarse, 'awgn_ratios', awgn_ratios, ...
        'ccdf_levels', ccdf_levels, 'n_fft', n_fft, 'num_export_points', num_export_points);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files);
end
