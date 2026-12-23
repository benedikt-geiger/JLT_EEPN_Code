%EXPORT_EIGENVALUES_FOR_PAPER Leading eigenvalues lambda_i of the Gram matrix A for the compensation
%schemes of paper Tab. II: numerical (eigs, matrix-free A*x) vs. derived (fig:instantaneous:eigenvalues).
%
%   Numerical  leading eigenvalues of A = H'*H/N_CD at the real N (eepn.theory.gram_matrix_operator)
%   Derived    eepn.theory.derived_eigenvalues: LO-PC and CPR exact, TR and AF<P> asymptotic
%              (spherical-Bessel zeros)
%   Eigenvalues unscaled by sigma_ph^2; LambdaNorm = lambda_i / (E{sigma2_EEPN,l}/sigma_ph^2 of LO-PC).
%
%   Export: <case>_numerical.csv and <case>_theory.csv (Index,Lambda,LambdaNorm, descending)
%   and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = eepn.io.export_folder('eigenvalues');

schemes = {'LOPC', 'CPR', 'TR', 'AF8'};     % paper Tab. II; AF<P> = compensation of order P
file_prefixes = {'LOPC', 'CPR', 'TR', 'AF'};   % as read by the TikZ file
num_eigenvalues = 30;                       % leading eigenvalues per scheme

cfg = system_config('Terrestrial');
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 2;           % only sizes cfg in init_parameter
cfg = init_parameter(cfg);
N = cfg.CD_memory;                          % paper N
N_CD = N + 1;
mean_LOPC = (N_CD^2 - 1)/(4*N_CD);          % E{sigma2_EEPN,l}/sigma_ph^2 of LO-PC

num_schemes = numel(schemes);

%% Theory
lambda_numerical = zeros(num_eigenvalues, num_schemes);
lambda_derived = zeros(num_eigenvalues, num_schemes);
for s = 1:num_schemes
    apply_A = eepn.theory.gram_matrix_operator(schemes{s}, N);
    lambda_numerical(:, s) = eepn.theory.leading_eigenvalues(apply_A, N, num_eigenvalues);
    derived = sort(eepn.theory.derived_eigenvalues(cfg, schemes{s}), 'descend');
    lambda_derived(:, s) = derived(1:num_eigenvalues);
end
max_deviation = max(abs(lambda_numerical - lambda_derived)./lambda_derived, [], 1);
fprintf('Max relative deviation numerical vs. derived (%s): %s\n', strjoin(schemes, ', '), mat2str(max_deviation, 2));

%% Quick look (paper figure: tikz/eigenvalues.tex)
index = (1:num_eigenvalues).';
colors = lines(num_schemes);
figure; hold on;
scheme_lines = gobjects(1, num_schemes);
for s = 1:num_schemes
    scheme_lines(s) = plot(index, lambda_derived(:, s)/mean_LOPC, '-', 'Color', colors(s, :));
    plot(index, lambda_numerical(:, s)/mean_LOPC, 'o', 'Color', colors(s, :));
end
set(gca, 'YScale', 'log'); grid on;
xlabel('Index i'); ylabel('\lambda_i / (E\{\sigma^2_{EEPN}\}/\sigma_{ph}^2 of LO-PC)');
title('lines: derived, markers: numerical');
legend(scheme_lines, schemes);

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    written_files = {};
    for s = 1:num_schemes
        eepn.io.write_csv(fullfile(out_dir, [file_prefixes{s} '_numerical.csv']), 'Index,Lambda,LambdaNorm', ...
            [index, lambda_numerical(:, s), lambda_numerical(:, s)/mean_LOPC]);
        eepn.io.write_csv(fullfile(out_dir, [file_prefixes{s} '_theory.csv']), 'Index,Lambda,LambdaNorm', ...
            [index, lambda_derived(:, s), lambda_derived(:, s)/mean_LOPC]);
        written_files = [written_files, strcat(file_prefixes{s}, {'_numerical.csv', '_theory.csv'})]; %#ok<AGROW>
    end
    parameters = struct('schemes', {schemes}, 'num_eigenvalues', num_eigenvalues, ...
        'numerical', 'eigs of A = H''H/N_CD, matrix-free A*x, tolerance 1e-13', ...
        'lambda_norm', 'Lambda/((N_CD^2-1)/(4 N_CD))');
    summary = struct('max_relative_deviation', max_deviation);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, written_files, summary);
end
