%COMPARE_DOWNSAMPLED_EIGENVALUES Toy example verifying that a downsampled
%H/A construction reproduces the largest eigenvalues of the full-size
%system, for all 3 compensation cases (Tex_Code/tex_files/09_derivation.tex,
%Tex_Code/tex_files/06_statistial_analysis.tex Sec. VI.B "Downsampled
%Version").
%
%   Combines the H/A-from-scratch construction of
%   compare_derived_vs_numerical_eigenvalues.m with the downsampling idea
%   of compare_CPR_modes_deep_tail_downsampled.m (itself citing
%   KnowledgeDataBase/BachelorStudi/HIWI.pdf, "Approximations for large
%   N_CD"): summing K consecutive i.i.d. Wiener phase increments is
%   *exactly* one coarser Wiener step of K times the variance, so a system
%   with window N_CD and per-step variance sigma^2 can be approximated by a
%   *smaller* system with window (N_CD+1)/K - 1 (aligned on n=N_CD+1, see K below) and per-step variance K*sigma^2.
%
%   N_CD_full is now large enough (2e4) that building/diagonalizing its
%   dense A is itself expensive - so, unlike the exploratory version of this
%   script, eig() is deliberately *never* called on the full-size A. The
%   full-size reference eigenvalues instead come only from the already
%   trusted closed-form formulas (Cases 1 & 2 match eig() to numerical
%   precision at any size we can afford to check, see
%   compare_derived_vs_numerical_eigenvalues.m). Only the *downsampled*
%   (N_CD_ds+1 = (N_CD_full+1)/K) system's A is actually built and diagonalized,
%   and both its closed-form and eig()-numeric eigenvalues are reported.
%
%   Case 1 - LO phase cancellation (app:derivation_LO): exact closed form.
%   Case 2 - CPR (app:derivation_CPR): exact closed form.
%   Case 3 - Adaptive filtering, order m=1 / timing recovery
%            (apdx:derivation_adaptive_filtering): no closed form; only the
%            downsampled system's numeric eigenvalues are compared against
%            the asymptotic full-size formula (calculate_theoretical_
%            eigenvalues_compensation.m). That formula scales exactly
%            linearly in cfg.CD_memory, so a "downsampled closed form"
%            would just reproduce it after multiplying by K - showing it
%            would be tautological, so only the numeric column is reported
%            for this case.
%
%   The comparison is reported across a spread of indices (1, 2, 5, ...,
%   N_CD_ds) rather than only the very top few, to show how the mismatch
%   between the downsampled and full systems grows with mode index.

clear; close all;
addpath('..');

%% Parameters
N_CD_full = 20000;  % "full" N_CD - deliberately too large to ever call eig() on
N_CD_ds = 1000;      % downsampled N_CD
% Alignment on the window *sample count* n = N_CD+1 (all eigenvalue families
% scale with n): N_CD_full+1 = K*(N_CD_ds+1), K real-valued. The naive choice
% N_CD_full = K*N_CD_ds makes the coarse window effectively K-1 fine samples
% too long, an O(1/N_CD_ds) scale bias (~1% at N_CD_ds=100); this alignment
% reduces it to O(1/N_CD_ds^2).
K = (N_CD_full + 1) / (N_CD_ds + 1);   % downsampling factor (~19.98)
AF_order = 1;         % m=1, timing recovery

assert(mod(N_CD_full, 2) == 0 && mod(N_CD_ds, 2) == 0, ...
    'N_CD_full and N_CD_ds must both be even (Case 1 needs M=N_CD/2 integer)');
assert(N_CD_ds > AF_order, 'N_CD_ds must exceed AF_order (Case 3 needs positive rank)');

cfg_full.CD_memory = N_CD_full;
cfg_ds.CD_memory = N_CD_ds;

tol_exact = 1e-6;          % relative tolerance: derived vs. numeric, both at N_CD_ds
tol_downsample_top = 0.01; % relative tolerance for the single largest cross-scale eigenvalue

report_idx_all = [1 2 5 10 20 50 100 200 500 1000];

fprintf('N_CD_full = %d (theory only - eig() skipped), K = %.3f, N_CD_ds = %d\n\n', ...
    N_CD_full, K, N_CD_ds);

%% Case 1: LO phase cancellation
fprintf('--- Case 1: LO phase cancellation ---\n');
[~, A_LO_ds] = build_H_LO(N_CD_ds);
lambda_LO_ds_numeric = sort(eig(A_LO_ds), 'descend');
lambda_LO_ds_derived = sort(calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg_ds), 'descend').';
check_exact_match(lambda_LO_ds_numeric, lambda_LO_ds_derived, tol_exact, 'Case 1 @ N_CD_ds');

lambda_LO_full_derived = sort(calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg_full), 'descend').';

idx = report_idx_all(report_idx_all <= N_CD_ds);
lambda_LO_full_ref = lambda_LO_full_derived(idx);
lambda_LO_ds_num_rescaled = K * lambda_LO_ds_numeric(idx);
lambda_LO_ds_der_rescaled = K * lambda_LO_ds_derived(idx);
rel_err_LO_numeric = abs(lambda_LO_ds_num_rescaled - lambda_LO_full_ref) ./ lambda_LO_full_ref;
rel_err_LO_derived = abs(lambda_LO_ds_der_rescaled - lambda_LO_full_ref) ./ lambda_LO_full_ref;

assert(rel_err_LO_numeric(1) < tol_downsample_top, ...
    'Case 1: top downsampled eigenvalue disagrees with the full system (rel. error %.3e)', rel_err_LO_numeric(1));
report_table_ds('Case 1: LO phase cancellation', idx, lambda_LO_full_ref, ...
    lambda_LO_ds_der_rescaled, lambda_LO_ds_num_rescaled, rel_err_LO_derived, rel_err_LO_numeric);

%% Case 2: CPR
fprintf('\n--- Case 2: CPR ---\n');
[~, A_CPR_ds] = build_H_CPR(N_CD_ds);
lambda_CPR_ds_numeric = sort(eig(A_CPR_ds), 'descend');
lambda_CPR_ds_derived = sort(calculate_theoretical_eigenvalues_CPR(cfg_ds), 'descend').';
check_exact_match(lambda_CPR_ds_numeric, lambda_CPR_ds_derived, tol_exact, 'Case 2 @ N_CD_ds');

lambda_CPR_full_derived = sort(calculate_theoretical_eigenvalues_CPR(cfg_full), 'descend').';

idx = report_idx_all(report_idx_all <= N_CD_ds);
lambda_CPR_full_ref = lambda_CPR_full_derived(idx);
lambda_CPR_ds_num_rescaled = K * lambda_CPR_ds_numeric(idx);
lambda_CPR_ds_der_rescaled = K * lambda_CPR_ds_derived(idx);
rel_err_CPR_numeric = abs(lambda_CPR_ds_num_rescaled - lambda_CPR_full_ref) ./ lambda_CPR_full_ref;
rel_err_CPR_derived = abs(lambda_CPR_ds_der_rescaled - lambda_CPR_full_ref) ./ lambda_CPR_full_ref;

assert(rel_err_CPR_numeric(1) < tol_downsample_top, ...
    'Case 2: top downsampled eigenvalue disagrees with the full system (rel. error %.3e)', rel_err_CPR_numeric(1));
report_table_ds('Case 2: CPR', idx, lambda_CPR_full_ref, ...
    lambda_CPR_ds_der_rescaled, lambda_CPR_ds_num_rescaled, rel_err_CPR_derived, rel_err_CPR_numeric);

%% Case 3: Adaptive filtering, order m=1 (timing recovery) -- numeric only
fprintf('\n--- Case 3: Adaptive filtering (m=%d) ---\n', AF_order);
[~, A_AF_ds] = build_H_AF(N_CD_ds, AF_order);
lambda_AF_ds_all = sort(eig(A_AF_ds), 'descend');
tol_zero_ds = 1e-8 * lambda_AF_ds_all(1);
assert(all(abs(lambda_AF_ds_all(end-AF_order+1:end)) < tol_zero_ds), ...
    'Case 3 @ N_CD_ds: expected %d numerically-zero eigenvalues (rank N_CD-m)', AF_order);
lambda_AF_ds_numeric = lambda_AF_ds_all(1:end-AF_order);
disp('Downsampled rank(A) = N_CD_ds - m confirmed numerically.');

lambda_AF_full_derived = sort(calculate_theoretical_eigenvalues_compensation(cfg_full, AF_order), 'descend').';

idx = report_idx_all(report_idx_all <= min(N_CD_ds - AF_order, numel(lambda_AF_full_derived)));
lambda_AF_full_ref = lambda_AF_full_derived(idx);
lambda_AF_ds_num_rescaled = K * lambda_AF_ds_numeric(idx);
rel_err_AF_numeric = abs(lambda_AF_ds_num_rescaled - lambda_AF_full_ref) ./ lambda_AF_full_ref;

fprintf(['Case 3 has no closed form and its downsampling is only approximate even in\n', ...
    'principle (the polynomial-fit projector does not commute exactly with decimation -\n', ...
    'see Sec. VI.B); only the numeric downsampled column is meaningful here.\n']);
fprintf('\n--- Case 3: Adaptive filtering (approximate): full (asymptotic) vs. K x downsampled (numeric) ---\n');
fprintf('%6s %14s %14s %12s\n', 'i', 'full (asympt.)', 'K x ds (num.)', 'rel. diff');
for i = 1:numel(idx)
    fprintf('%6d %14.6e %14.6e %12.3e\n', idx(i), lambda_AF_full_ref(i), lambda_AF_ds_num_rescaled(i), rel_err_AF_numeric(i));
end

%% Plot: full-derived (trusted) vs. K*downsampled (numeric), per case, over the full downsampled range
figure();

i_full_range = 1:N_CD_ds;
subplot(1,3,1);
semilogy(i_full_range, lambda_LO_full_derived(i_full_range), '-', ...
    i_full_range, K*lambda_LO_ds_numeric, '--');
xlabel('index i'); ylabel('\lambda_i');
title(sprintf('Case 1: LO-PC (N_{CD}=%d vs. %d)', N_CD_full, N_CD_ds));
legend('full (derived)', sprintf('K \\times downsampled (K=%.3f, numeric)', K), 'Location', 'best'); grid on;

subplot(1,3,2);
semilogy(i_full_range, lambda_CPR_full_derived(i_full_range), '-', ...
    i_full_range, K*lambda_CPR_ds_numeric, '--');
xlabel('index i'); ylabel('\lambda_i');
title(sprintf('Case 2: CPR (N_{CD}=%d vs. %d)', N_CD_full, N_CD_ds));
legend('full (derived)', sprintf('K \\times downsampled (K=%.3f, numeric)', K), 'Location', 'best'); grid on;

subplot(1,3,3);
i_af_range = 1:min(N_CD_ds - AF_order, numel(lambda_AF_full_derived));
semilogy(i_af_range, lambda_AF_full_derived(i_af_range), '-', ...
    i_af_range, K*lambda_AF_ds_numeric(i_af_range), '--');
xlabel('index i'); ylabel('\lambda_i');
title(sprintf('Case 3: AF m=%d, approximate', AF_order));
legend('full (asymptotic)', sprintf('K \\times downsampled (K=%.3f, numeric)', K), 'Location', 'best'); grid on;

sgtitle('Full (theory) vs. K \times downsampled (theory/numeric) eigenvalues');

%% Local functions
function [H, A] = build_H_LO(N)
%BUILD_H_LO H and A for Case 1 (LO phase cancellation), eq. app:derivation_LO.
    M = N/2;
    D_M = triu(ones(M));
    H = [D_M, zeros(M); zeros(1,M), zeros(1,M); zeros(M), -D_M.'];
    A = (H.' * H) / (N + 1);
end

function [H, A] = build_H_CPR(N)
%BUILD_H_CPR H and A for Case 2 (CPR), eq. app:derivation_CPR.
    D = triu(ones(N+1, N));
    E = ones(N+1);
    H = (eye(N+1) - E/(N+1)) * D;
    A = (H.' * H) / (N + 1);
end

function [H, A] = build_H_AF(N, order)
%BUILD_H_AF H and A for Case 3 (adaptive filtering, degree <= order
%polynomial fit), eq. apdx:derivation_adaptive_filtering.
    D = triu(ones(N+1, N));
    k = (0:N).';
    u = k / N;
    V_m = u .^ (0:order);
    P_m = V_m * ((V_m.' * V_m) \ V_m.');
    R_m = eye(N+1) - P_m;
    H = R_m * D;
    A = (H.' * H) / (N + 1);
end

function check_exact_match(lambda_numeric, lambda_derived, tol_exact, label)
%CHECK_EXACT_MATCH Assert two same-size eigenvalue vectors agree to
%   numerical precision and report it.
    rel_err = max(abs(lambda_numeric - lambda_derived) ./ lambda_derived);
    assert(rel_err < tol_exact, '%s: derived and numeric eigenvalues disagree (max rel. error %.3e)', ...
        label, rel_err);
    fprintf('%s: eig(A) matches the derived formula to numerical precision (max rel. error %.3e).\n', ...
        label, rel_err);
end

function report_table_ds(title_str, idx, full_ref, ds_der_rescaled, ds_num_rescaled, rel_err_derived, rel_err_numeric)
%REPORT_TABLE_DS Print the full (trusted, derived) vs. K x downsampled
%   (both derived and numeric) eigenvalue comparison at the given indices.
    fprintf('\n--- %s: full (derived) vs. K x downsampled (derived/numeric) ---\n', title_str);
    fprintf('%6s %14s %14s %14s %12s %12s\n', 'i', 'full', 'K x ds (der.)', 'K x ds (num.)', 'rel.diff der.', 'rel.diff num.');
    for i = 1:numel(idx)
        fprintf('%6d %14.6e %14.6e %14.6e %12.3e %12.3e\n', idx(i), full_ref(i), ...
            ds_der_rescaled(i), ds_num_rescaled(i), rel_err_derived(i), rel_err_numeric(i));
    end
end
