function tests = test_theory
%TEST_THEORY Tests of eepn.theory against the closed forms of Tex_Code/notation.tex.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(fileparts(mfilename('fullpath')))));
end

function test_lo_phase_cancellation_eigenvalues(testCase)
    N = 40; N_CD = N + 1; M = N/2;
    i = (1:M).';
    pair = 1./(4*N_CD*sin((2*i - 1)*pi/(2*N_CD)).^2);
    expected = sort([pair; pair], 'descend');
    lambda = sort(eig(eepn.theory.gram_matrix('LO', N)), 'descend');
    verifyEqual(testCase, lambda, expected, 'RelTol', 1e-10);
end

function test_cpr_eigenvalues(testCase)
    N = 40; N_CD = N + 1;
    i = (1:N).';
    expected = 1./(4*N_CD*sin(i*pi/(2*N_CD)).^2);
    lambda = sort(eig(eepn.theory.gram_matrix('CPR', N)), 'descend');
    verifyEqual(testCase, lambda, expected, 'RelTol', 1e-10);
end

function test_mean_distortion_power(testCase)
    % trace(A) = E{sigma2_EEPN,l}/sigma_ph^2
    N = 60; N_CD = N + 1;
    verifyEqual(testCase, trace(eepn.theory.gram_matrix('LO', N)), (N_CD^2 - 1)/(4*N_CD), 'RelTol', 1e-12);
    verifyEqual(testCase, trace(eepn.theory.gram_matrix('CPR', N)), (N_CD^2 - 1)/(6*N_CD), 'RelTol', 1e-12);
end

function test_timing_recovery_matches_linear_fit(testCase)
    N = 50;
    increment_to_phase = triu(ones(N+1, N));
    u = (0:N).'/N;
    V = [ones(N+1, 1), u];
    H = (eye(N+1) - V*((V.'*V)\V.'))*increment_to_phase;
    expected = (H.'*H)/(N + 1);
    verifyEqual(testCase, eepn.theory.gram_matrix('TR', N), expected, 'AbsTol', 1e-12*max(abs(expected(:))));
    verifyEqual(testCase, eepn.theory.gram_matrix('order', N, 1), eepn.theory.gram_matrix('TR', N));
    verifyEqual(testCase, eepn.theory.gram_matrix('order', N, 0), eepn.theory.gram_matrix('CPR', N));
end

function test_rank_after_compensation_of_order_P(testCase)
    N = 60; P = 4;
    lambda = eepn.theory.drop_zero_eigenvalues(eig(eepn.theory.gram_matrix('order', N, P)));
    verifyNumElements(testCase, lambda, N - P);
    verifyTrue(testCase, iscolumn(lambda));
end

function test_unknown_scheme_is_rejected(testCase)
    verifyError(testCase, @() eepn.theory.gram_matrix('AF', 10), 'eepn:theory:unknownScheme');
end

function test_block_gram_matrix(testCase)
    N = 30; B = 7;
    A = eepn.theory.gram_matrix('CPR', N);
    verifyEqual(testCase, eepn.theory.block_gram_matrix(A, 1), A);
    A_block = eepn.theory.block_gram_matrix(A, B);
    verifySize(testCase, A_block, [N + B - 1, N + B - 1]);
    % Block averaging keeps the mean: trace(Abar(B)) = trace(A).
    verifyEqual(testCase, trace(A_block), trace(A), 'RelTol', 1e-12);
end

function test_orthonormal_polynomial_basis(testCase)
    N_CD = 41; P = 6;
    basis = eepn.theory.orthonormal_polynomial_basis(N_CD, P);
    verifyEqual(testCase, basis.'*basis, eye(P + 1), 'AbsTol', 1e-12);
    % Positive leading coefficient: psi_p correlates positively with the monomial of degree p.
    M = (N_CD - 1)/2;
    t = (-M:M).'/M;
    verifyGreaterThan(testCase, sum(basis.*(t.^(0:P)), 1), 0);
    verifyError(testCase, @() eepn.theory.orthonormal_polynomial_basis(40, 2), 'eepn:theory:evenWindow');
end

function test_operator_matches_matrix(testCase)
    N = 60;
    x = randn(RandStream('mt19937ar', 'Seed', 1), N, 1);
    schemes = {'LO', 'CPR', 'TR', 'order'};
    for k = 1:numel(schemes)
        A = eepn.theory.gram_matrix(schemes{k}, N, 3);
        apply_A = eepn.theory.gram_matrix_operator(schemes{k}, N, 3);
        verifyEqual(testCase, apply_A(x), A*x, 'AbsTol', 1e-12*norm(A*x), schemes{k});
    end
end

function test_leading_eigenvalues(testCase)
    % N = 60 uses the dense branch, N = 400 the eigs branch.
    for N = [60 400]
        k = 5;
        expected = sort(eig(eepn.theory.gram_matrix('order', N, 2)), 'descend');
        lambda = eepn.theory.leading_eigenvalues(eepn.theory.gram_matrix_operator('order', N, 2), N, k);
        verifyEqual(testCase, lambda, expected(1:k), 'RelTol', 1e-9);
    end
end

function test_psd_on_fft_grid_matches_dtft(testCase)
    T_sym = 1e-10; nfft = 256;
    autocovariance = exp(-(0:20).'/5);
    nu = (0:nfft/2).'/(nfft*T_sym);
    verifyEqual(testCase, eepn.theory.psd_on_fft_grid(autocovariance, nfft, T_sym), ...
        eepn.theory.psd_from_autocovariance(autocovariance, nu, T_sym), 'RelTol', 1e-10);
    % Rows of frequencies give the same column.
    verifyEqual(testCase, eepn.theory.psd_from_autocovariance(autocovariance, nu.', T_sym), ...
        eepn.theory.psd_from_autocovariance(autocovariance, nu, T_sym));
end

function test_residual_phase(testCase)
    N_CD = 21; M = (N_CD - 1)/2;
    k = (-M:M).';
    basis = eepn.theory.orthonormal_polynomial_basis(N_CD, 3);
    quadratic_phase = [0.3 + 0.1*k - 0.02*k.^2, 1 - 0.05*k.^2];
    verifyEqual(testCase, eepn.theory.residual_phase(quadratic_phase, [0.3 1], 2, basis), zeros(N_CD, 2), 'AbsTol', 1e-12);
    verifyEqual(testCase, eepn.theory.residual_phase(quadratic_phase, [0.3 1], NaN, basis), quadratic_phase - [0.3 1]);
end
