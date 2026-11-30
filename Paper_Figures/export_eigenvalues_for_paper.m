%EXPORT_EIGENVALUES_FOR_PAPER Leading eigenvalues of A = H'*H/(N_CD+1) for
%LO phase cancellation, CPR and order-m adaptive filtering: numerical
%eigendecomposition vs. the derived formulas, exported as CSV for the paper
%figure Tex_Code/tikz/eigenvalues.tex.
%
%   This is compare_derived_vs_numerical_eigenvalues.m at the real N_CD of a
%   system_config preset instead of the toy N_CD = 40. A has size N_CD x
%   N_CD, so only the leading num_eigenvalues eigenvalues are computed, with
%   eigs and a matrix-free A*x built from cumulative sums and the polynomial
%   projector (O(N_CD*m) per product, no dense matrix). The residual maps H
%   are the ones of Tex_Code/tex_files/06_statistial_analysis.tex and
%   09_derivation.tex:
%     LO-PC  H = blkdiag-type map with M = N_CD/2 (D_M, 0, -D_M'),
%     CPR    H = (I - E/(N_CD+1)) D,
%     AF     H = (I - P_m) D, P_m the projector on polynomials of degree <= m.
%   The matrix-free operator (eepn.theory.gram_matrix_operator) is tested
%   against the explicit matrices in Code/tests/test_theory.m.
%
%   Derived eigenvalues: calculate_theoretical_eigenvalues_LO_phase_
%   cancellation.m, ..._CPR.m (exact) and ..._compensation.m (asymptotic
%   spherical-Bessel approximation, two interleaved families). All are
%   unscaled by the Wiener increment variance.
%
%   Export to Tex_Code/data/eigenvalues/, per scheme LOPC, CPR, AF:
%     <scheme>_numerical.csv   Index,Lambda   (descending)
%     <scheme>_theory.csv      Index,Lambda   (descending)
%     run_parameters.txt

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk (.mat in Code/results/, CSV in Tex_Code/data/)? Default false: a plain run
% only computes, prints and plots. Set to true deliberately for a (re-)export.
save_results = strcmp(getenv('EEPN_EIG_SAVE'), '1');   % or EEPN_EIG_SAVE=1
out_dir = getenv('EEPN_EIG_DIR');                     % default: Tex_Code/data/eigenvalues

system_name = 'Terrestrial';                % see configs/system_config.m
AF_order = 8;                               % order P of the higher-order compensation (paper: fixed cases LO-PC, CPR, TR, P = 8)
num_eigenvalues = 30;                       % leading eigenvalues per scheme

cfg = system_config(system_name);
cfg.num_transmission_symbols = 2;           % placeholder: only the derived scalars (CD_memory) are needed
cfg.oversampling_factor = 2;
cfg = init_parameter(cfg);
N = cfg.CD_memory;
fprintf('System %s: N_CD = %d, leading %d eigenvalues, AF order m = %d\n', system_name, N, num_eigenvalues, AF_order);

%% Numerical and derived eigenvalues at the real N_CD
schemes = {'LOPC', 'CPR', 'TR', 'AF'};
labels = {'LO phase cancellation', 'CPR (P = 0)', 'Timing recovery (P = 1)', sprintf('Higher-order compensation (P = %d)', AF_order)};
operator_scheme = {'LO', 'CPR', 'TR', 'order'};
operator_order = [NaN, NaN, NaN, AF_order];  % only used by 'order'
num_cases = numel(schemes);
lambda_num = zeros(num_eigenvalues, num_cases);
lambda_th = zeros(num_eigenvalues, num_cases);

lam_all = cell(1, num_cases);
lam_all{1} = calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg);
lam_all{2} = calculate_theoretical_eigenvalues_CPR(cfg);
lam_all{3} = calculate_theoretical_eigenvalues_compensation(cfg, 1);
lam_all{4} = calculate_theoretical_eigenvalues_compensation(cfg, AF_order);
% Normalization of the figure: mean EEPN distortion power of LO-PC in units of sigma_ph^2,
% E{sigma2_EEPN,l}/sigma_ph^2 = (N_CD^2 - 1)/(4 N_CD) with N_CD = N + 1.
N_CD = N + 1;
mean_LOPC = (N_CD^2 - 1)/(4*N_CD);
for c = 1:num_cases
    t0 = tic;
    apply_A = eepn.theory.gram_matrix_operator(operator_scheme{c}, N, operator_order(c));
    lambda_num(:, c) = eepn.theory.leading_eigenvalues(apply_A, N, num_eigenvalues);
    s = sort(lam_all{c}(:), 'descend');
    lambda_th(:, c) = s(1:num_eigenvalues);
    rel = abs(lambda_num(:, c) - lambda_th(:, c))./lambda_th(:, c);
    fprintf('%-26s eigs %.1f s | relative deviation numerical vs. derived: max %.2e, i = 1: %.2e, i = %d: %.2e\n', ...
        labels{c}, toc(t0), max(rel), rel(1), num_eigenvalues, rel(end));
end
% LO-PC has every eigenvalue twice (two identical diagonal blocks).
pair_dev = max(abs(lambda_num(1:2:end, 1) - lambda_num(2:2:end, 1))./lambda_num(1:2:end, 1));
assert(pair_dev < 1e-8, 'LO-PC eigenvalue pairs not resolved by eigs (%.2e).', pair_dev);

%% Export
index = (1:num_eigenvalues).';
if save_results
    if isempty(out_dir)
        out_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Tex_Code', 'data', 'eigenvalues');
    end
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    for c = 1:num_cases
        eepn.io.write_csv(fullfile(out_dir, [schemes{c} '_numerical.csv']), 'Index,Lambda,LambdaNorm', [index, lambda_num(:, c), lambda_num(:, c)/mean_LOPC]);
        eepn.io.write_csv(fullfile(out_dir, [schemes{c} '_theory.csv']), 'Index,Lambda,LambdaNorm', [index, lambda_th(:, c), lambda_th(:, c)/mean_LOPC]);
    end

    fid = fopen(fullfile(out_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'script = Code/Paper_Figures/export_eigenvalues_for_paper.m\n');
    fprintf(fid, 'date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'matlab_version = %s\n', version);
    fprintf(fid, 'system = %s\n', system_name);
    fprintf(fid, 'AF_order_P = %d (TR: P = 1)\n', AF_order);
    fprintf(fid, 'LambdaNorm = Lambda/((N_CD^2-1)/(4 N_CD)), i.e. lambda_i sigma_ph^2 / E{sigma2_EEPN,l} of LO-PC, N_CD = %d\n', N_CD);
    fprintf(fid, 'leading_eigenvalues = %d (descending)\n', num_eigenvalues);
    fprintf(fid, 'numerical = eigs of A = H''H/(N_CD+1), matrix-free A*x, tolerance 1e-13\n');
    fprintf(fid, 'theory = calculate_theoretical_eigenvalues_{LO_phase_cancellation,CPR,compensation}; AF is the asymptotic Bessel-zero approximation\n');
    fprintf(fid, 'eigenvalues unscaled by the Wiener increment variance sigma_ph^2 = 2*pi*linewidth/symbol_rate\n');
    for c = 1:num_cases
        rel = abs(lambda_num(:, c) - lambda_th(:, c))./lambda_th(:, c);
        fprintf(fid, '%s: max relative deviation numerical vs. theory = %.3e\n', schemes{c}, max(rel));
    end
    cfg_fields = fieldnames(cfg);
    for i = 1:numel(cfg_fields)
        value = cfg.(cfg_fields{i});
        if ischar(value)
            fprintf(fid, 'cfg.%s = %s\n', cfg_fields{i}, value);
        elseif isnumeric(value) && isscalar(value)
            fprintf(fid, 'cfg.%s = %.10g\n', cfg_fields{i}, value);
        end
    end
    fclose(fid);
    fprintf('Exported to %s\n', out_dir);
else
    fprintf('save_results = false: nothing written to disk (set save_results = true at the top of the script to export).\n');
end

%% Quick look (the paper figure is Tex_Code/tikz/eigenvalues.tex)
figure(); hold on;
colors = lines(num_cases);
for c = 1:num_cases
    semilogy(index, lambda_th(:, c), '-', 'Color', colors(c, :), 'LineWidth', 1.2);
    semilogy(index, lambda_num(:, c), 'o', 'Color', colors(c, :), 'LineWidth', 1.2);
end
set(gca, 'YScale', 'log'); grid on;
xlabel('Index i'); ylabel('\lambda_i');
title(sprintf('Leading eigenvalues of A (N_{CD} = %d): solid = derived, markers = numerical', N));
legend(reshape([labels; strcat(labels, ' (numerical)')], 1, []), 'Location', 'northeast');
