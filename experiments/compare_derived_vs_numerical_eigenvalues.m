%COMPARE_DERIVED_VS_NUMERICAL_EIGENVALUES Toy example verifying the
%appendix derivation H -> A -> eigenvalues for all 3 compensation cases
%(Tex_Code/tex_files/09_derivation.tex).
%
%   For each case the residual matrix H is built exactly as derived in the
%   appendix, A := H'*H/(N_CD+1) is formed, and eig(A) is compared against
%   the closed-form/derived eigenvalues already implemented in
%   calculate_theoretical_eigenvalues_LO_phase_cancellation.m,
%   calculate_theoretical_eigenvalues_CPR.m and
%   calculate_theoretical_eigenvalues_compensation.m. This both documents
%   the derivation in runnable form and regression-checks those functions
%   against a from-scratch construction of H and A.
%
%   Case 1 - LO phase cancellation, appendix label app:derivation_LO.
%   Case 2 - CPR (order-0 compensation), appendix label app:derivation_CPR.
%   Case 3 - Adaptive filtering, order m=1 (timing recovery), appendix
%            label apdx:derivation_adaptive_filtering. The appendix gives
%            no exact closed-form eigenvalues at finite N_CD for this case
%            (only an asymptotic, large-N_CD continuum approximation via
%            spherical Bessel zeros), so agreement with eig(A_AF) is only
%            approximate here and improves as N_CD grows - unlike Cases 1
%            & 2, which must match to numerical precision.
%
%   N_CD is deliberately tiny (a "toy example") compared to realistic
%   system values (~1e3-1e4, see Tex_Code/tex_files/02_system_model.tex)
%   purely to keep this script trivially fast; increase it to see Case 3's
%   asymptotic approximation improve.
%
%   See also Code/experiments/eigenvalues_time.m, an earlier unfinished
%   scratch attempt at the Case-2-style construction.

clear; close all;
addpath('..');

%% Parameters
N_CD = 40;        % toy chromatic-dispersion memory (even)
AF_order = 1;      % polynomial order m for Case 3 (m=1 -> timing recovery)

cfg.CD_memory = N_CD;
M = N_CD/2;

D = triu(ones(N_CD+1, N_CD));   % common cumulative-sum matrix, eq:apdx:cumulative_sum

tol_exact = 1e-8;  % relative-tolerance for the exact closed-form cases (1 & 2)

%% Case 1: LO phase cancellation
D_M = triu(ones(M));            % upper-left M x M block of D
H_LO = [D_M, zeros(M); zeros(1,M), zeros(1,M); zeros(M), -D_M.'];
A_LO = (H_LO.' * H_LO) / (N_CD + 1);

lambda_LO_numeric = sort(eig(A_LO));
lambda_LO_derived = sort(calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg)).';

rel_err_LO = max(abs(lambda_LO_numeric - lambda_LO_derived) ./ lambda_LO_derived);
assert(rel_err_LO < tol_exact, ...
    'Case 1 (LO-PC): derived and numeric eigenvalues disagree (max rel. error %.3e)', rel_err_LO);
disp('Case 1 (LO phase cancellation): eig(A) matches the derived formula to numerical precision.');

%% Case 2: CPR
E = ones(N_CD+1);
H_CPR = (eye(N_CD+1) - E/(N_CD+1)) * D;
A_CPR = (H_CPR.' * H_CPR) / (N_CD + 1);

lambda_CPR_numeric = sort(eig(A_CPR));
lambda_CPR_derived = sort(calculate_theoretical_eigenvalues_CPR(cfg)).';

rel_err_CPR = max(abs(lambda_CPR_numeric - lambda_CPR_derived) ./ lambda_CPR_derived);
assert(rel_err_CPR < tol_exact, ...
    'Case 2 (CPR): derived and numeric eigenvalues disagree (max rel. error %.3e)', rel_err_CPR);
disp('Case 2 (CPR): eig(A) matches the derived formula to numerical precision.');

%% Case 3: Adaptive filtering, order m=1 (timing recovery)
k = (0:N_CD).';
u = k / N_CD;
V_m = u .^ (0:AF_order);                      % design matrix, eq:apdx:adaptive:design_matrix
P_m = V_m * ((V_m.' * V_m) \ V_m.');           % eq:apdx:adaptive:projector
R_m = eye(N_CD+1) - P_m;
H_AF = R_m * D;
A_AF = (H_AF.' * H_AF) / (N_CD + 1);

lambda_AF_numeric_all = sort(eig(A_AF), 'descend');

% rank(A_AF) = N_CD - m: the smallest AF_order eigenvalues should vanish
assert(all(abs(lambda_AF_numeric_all(end-AF_order+1:end)) < tol_exact), ...
    'Case 3 (Adaptive filtering): expected %d numerically-zero eigenvalues (rank N_CD-m)', AF_order);
lambda_AF_numeric = lambda_AF_numeric_all(1:end-AF_order);
disp('Case 3 (Adaptive filtering): rank(A) = N_CD - m confirmed numerically.');

lambda_AF_derived_all = sort(calculate_theoretical_eigenvalues_compensation(cfg, AF_order), 'descend').';
n_compare = min(numel(lambda_AF_numeric), numel(lambda_AF_derived_all));
lambda_AF_numeric_top = lambda_AF_numeric(1:n_compare);
lambda_AF_derived_top = lambda_AF_derived_all(1:n_compare);
rel_err_AF = abs(lambda_AF_numeric_top - lambda_AF_derived_top) ./ lambda_AF_derived_top;

fprintf(['Case 3 (Adaptive filtering): the derived formula is an asymptotic\n', ...
    '  (large-N_CD, continuum) approximation, not an exact finite-N_CD result -\n', ...
    '  at N_CD = %d, only rough agreement on the leading eigenvalues is expected\n', ...
    '  (max rel. error over top %d: %.3e; try a larger N_CD to see it improve).\n'], ...
    N_CD, n_compare, max(rel_err_AF));

%% Reporting tables
fprintf('\n--- Case 1: LO phase cancellation ---\n');
fprintf('%4s %14s %14s %12s\n', 'i', 'derived', 'numeric', 'rel. diff');
for i = 1:numel(lambda_LO_derived)
    fprintf('%4d %14.6e %14.6e %12.3e\n', i, lambda_LO_derived(i), lambda_LO_numeric(i), ...
        abs(lambda_LO_numeric(i)-lambda_LO_derived(i))/lambda_LO_derived(i));
end

fprintf('\n--- Case 2: CPR ---\n');
fprintf('%4s %14s %14s %12s\n', 'i', 'derived', 'numeric', 'rel. diff');
for i = 1:numel(lambda_CPR_derived)
    fprintf('%4d %14.6e %14.6e %12.3e\n', i, lambda_CPR_derived(i), lambda_CPR_numeric(i), ...
        abs(lambda_CPR_numeric(i)-lambda_CPR_derived(i))/lambda_CPR_derived(i));
end

fprintf('\n--- Case 3: Adaptive filtering (m=%d), top %d of N_CD-m=%d, approximate only ---\n', ...
    AF_order, n_compare, numel(lambda_AF_numeric));
fprintf('%4s %14s %14s %12s\n', 'i', 'derived', 'numeric', 'rel. diff');
for i = 1:n_compare
    fprintf('%4d %14.6e %14.6e %12.3e\n', i, lambda_AF_derived_top(i), lambda_AF_numeric_top(i), rel_err_AF(i));
end

%% Plot: derived vs. numeric eigenvalues per case
figure();

subplot(1,3,1);
semilogy(1:numel(lambda_LO_derived), lambda_LO_derived, 'o-', ...
    1:numel(lambda_LO_numeric), lambda_LO_numeric, 'x--');
xlabel('index i'); ylabel('\lambda_i'); title('Case 1: LO phase cancellation');
legend('derived', 'numeric (eig)', 'Location', 'best'); grid on;

subplot(1,3,2);
semilogy(numel(lambda_CPR_derived):-1:1, lambda_CPR_derived, 'o-', ...
    1:numel(lambda_CPR_numeric), lambda_CPR_numeric, 'x--');
xlabel('index i'); ylabel('\lambda_i'); title('Case 2: CPR');
legend('derived', 'numeric (eig)', 'Location', 'best'); grid on;

eigenvalue_offset = AF_order;

subplot(1,3,3);
semilogy(1+eigenvalue_offset:n_compare+eigenvalue_offset, lambda_AF_derived_top, 'o-', 1+eigenvalue_offset:n_compare+eigenvalue_offset, lambda_AF_numeric_top, 'x--');
xlabel('index i (top eigenvalues)'); ylabel('\lambda_i');
title(sprintf('Case 3: Adaptive filtering (m=%d), asymptotic only', AF_order));
legend('derived (asymptotic)', 'numeric (eig)', 'Location', 'best'); grid on;

sgtitle('Derived vs. numerical eigenvalues of A = H^T H / (N_{CD}+1)');
