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
    lambda = sort(eig(eepn.theory.gram_matrix('LOPC', N)), 'descend');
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
    verifyEqual(testCase, trace(eepn.theory.gram_matrix('LOPC', N)), (N_CD^2 - 1)/(4*N_CD), 'RelTol', 1e-12);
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
    verifyEqual(testCase, eepn.theory.gram_matrix('AF1', N), eepn.theory.gram_matrix('TR', N));
    verifyEqual(testCase, eepn.theory.gram_matrix('AF0', N), eepn.theory.gram_matrix('CPR', N));
end

function test_rank_after_compensation_of_order_P(testCase)
    N = 60; P = 4;
    lambda = eepn.theory.drop_zero_eigenvalues(eig(eepn.theory.gram_matrix(sprintf('AF%d', P), N)));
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
    % Evaluation at arbitrary points: on the grid it reproduces the sampled basis; psi_0 is constant.
    verifyEqual(testCase, eepn.theory.orthonormal_polynomial_basis(N_CD, P, t), basis, 'AbsTol', 1e-12);
    at_center = eepn.theory.orthonormal_polynomial_basis(N_CD, P, [0; 0.37]);
    verifyEqual(testCase, at_center(:, 1), basis(1, 1)*[1; 1], 'AbsTol', 1e-14);
    verifyEqual(testCase, at_center(1, 2:2:end), zeros(1, numel(2:2:P)), 'AbsTol', 1e-14);   % odd psi_p vanish at 0
end

function test_operator_matches_matrix(testCase)
    N = 60;
    x = randn(RandStream('mt19937ar', 'Seed', 1), N, 1);
    schemes = {'LOPC', 'CPR', 'TR', 'AF3'};
    for k = 1:numel(schemes)
        A = eepn.theory.gram_matrix(schemes{k}, N);
        apply_A = eepn.theory.gram_matrix_operator(schemes{k}, N);
        verifyEqual(testCase, apply_A(x), A*x, 'AbsTol', 1e-12*norm(A*x), schemes{k});
    end
end

function test_leading_eigenvalues(testCase)
    % N = 60 uses the dense branch, N = 400 the eigs branch.
    for N = [60 400]
        k = 5;
        expected = sort(eig(eepn.theory.gram_matrix('AF2', N)), 'descend');
        lambda = eepn.theory.leading_eigenvalues(eepn.theory.gram_matrix_operator('AF2', N), N, k);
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

function test_compensation_order(testCase)
    verifyTrue(testCase, isnan(eepn.theory.compensation_order('LOPC')));
    verifyEqual(testCase, eepn.theory.compensation_order('CPR'), 0);
    verifyEqual(testCase, eepn.theory.compensation_order('TR'), 1);
    verifyEqual(testCase, eepn.theory.compensation_order('AF8'), 8);
    verifyEqual(testCase, eepn.theory.compensation_order('AF16'), 16);
    verifyError(testCase, @() eepn.theory.compensation_order('AF'), 'eepn:theory:unknownScheme');
end

function test_derived_eigenvalues(testCase)
    cfg.CD_memory = 40;
    verifyEqual(testCase, eepn.theory.derived_eigenvalues(cfg, 'LOPC'), calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg));
    verifyEqual(testCase, eepn.theory.derived_eigenvalues(cfg, 'CPR'), calculate_theoretical_eigenvalues_CPR(cfg));
    verifyEqual(testCase, eepn.theory.derived_eigenvalues(cfg, 'TR'), calculate_theoretical_eigenvalues_compensation(cfg, 1));
    verifyEqual(testCase, eepn.theory.derived_eigenvalues(cfg, 'AF5'), calculate_theoretical_eigenvalues_compensation(cfg, 5));
end

function test_model_distortion_power_matches_genie_receivers(testCase)
    % The model must equal the model output of the receivers in their genie-aided mode.
    cfg = paper_receiver_config(struct());
    cfg.CD_memory = 40;
    cfg.compensation_order = 3;
    stream = RandStream('mt19937ar', 'Seed', 5);
    num_symbols = 3000;
    Rx_phi = cumsum(0.01*randn(stream, 2*num_symbols, 1));
    Rx = exp(1j*2*pi*rand(stream, num_symbols, 1));
    [~, timing_model] = timing_recovery(Rx, [], Rx, Rx_phi, cfg);
    [~, order_model] = full_compensation(Rx, Rx, Rx_phi, cfg);
    verifyEqual(testCase, eepn.theory.model_distortion_power(Rx_phi, cfg, 'TR'), timing_model(:));
    verifyEqual(testCase, eepn.theory.model_distortion_power(Rx_phi, cfg, 'AF3'), order_model(:));
    cfg.timing_recovery_cutoff_hz = 1e6;
    verifyError(testCase, @() eepn.theory.model_distortion_power(Rx_phi, cfg, 'TR'), 'eepn:theory:timingLowPass');
end

function test_block_eigenvalues(testCase)
    A = eepn.theory.gram_matrix('TR', 30);
    K = 3.5; B = 9;
    lambda = eepn.theory.block_eigenvalues(A, K, B);
    verifyTrue(testCase, iscolumn(lambda) && all(lambda > 0));
    % The sum of the eigenvalues is K times the mean, which block averaging keeps.
    verifyEqual(testCase, sum(lambda), K*trace(A), 'RelTol', 1e-10);
end

function test_residual_phase(testCase)
    N_CD = 21; M = (N_CD - 1)/2;
    k = (-M:M).';
    basis = eepn.theory.orthonormal_polynomial_basis(N_CD, 3);
    quadratic_phase = [0.3 + 0.1*k - 0.02*k.^2, 1 - 0.05*k.^2];
    verifyEqual(testCase, eepn.theory.residual_phase(quadratic_phase, [0.3 1], 2, basis), zeros(N_CD, 2), 'AbsTol', 1e-12);
    verifyEqual(testCase, eepn.theory.residual_phase(quadratic_phase, [0.3 1], NaN, basis), quadratic_phase - [0.3 1]);
end

function test_lo_phase_cancellation_eigenvalue_pairs(testCase)
    % LO-PC has two identical diagonal blocks, so eigs must return every leading eigenvalue twice.
    N = 400;
    lambda = eepn.theory.leading_eigenvalues(eepn.theory.gram_matrix_operator('LOPC', N), N, 10);
    verifyEqual(testCase, lambda(1:2:end), lambda(2:2:end), 'RelTol', 1e-8);
end

function test_exact_autocovariance(testCase)
    % C(0) = Var{sigma2_EEPN,l} and the continuum closed forms of the paper table, s = 1 - |dl|/N_CD.
    cfg.CD_memory = 2000; cfg.linewidth = 1/(2*pi); cfg.symbol_rate = 1;   % sigma_ph^2 = 1
    N_CD = cfg.CD_memory + 1;
    s = 1 - (0:cfg.CD_memory).'/N_CD;
    closed_form.LOPC = (s >= 0.5).*((2*s - 1).^4 + 1 - 8*(1 - s).^4)/48 + (s < 0.5).*s.^4/6;
    closed_form.CPR = s.^4.*(15 - 18*s + 5*s.^2)/90;
    closed_form.TR = s.^4.*(1/6 - 4*s/5 + 14*s.^2/9 - 32*s.^3/21 + 47*s.^4/60 - s.^5/5 + s.^6/50);
    for scheme = {'LOPC', 'CPR', 'TR'}
        [C, mean_power] = eepn.theory.exact_autocovariance(cfg, scheme{1});
        verifyEqual(testCase, numel(C), cfg.CD_memory + 1);
        verifyEqual(testCase, C(end), 0);
        verifyEqual(testCase, C, closed_form.(scheme{1})*N_CD^2, 'AbsTol', 1e-3*C(1), scheme{1});
        lambda = eepn.theory.derived_eigenvalues(cfg, scheme{1});
        if ~strcmp(scheme{1}, 'TR')         % derived TR eigenvalues are asymptotic
            [mean_derived, variance_derived] = calculate_theoretical_moments(lambda, cfg);
            verifyEqual(testCase, [mean_power, C(1)], [mean_derived, variance_derived], 'RelTol', 1e-10, scheme{1});
        end
    end
end

function test_block_variance_ratio(testCase)
    cfg.CD_memory = 200; cfg.linewidth = 1/(2*pi); cfg.symbol_rate = 1;
    [ratio, asymptote] = eepn.theory.block_variance_ratio(cfg, 'CPR', [1 50 2000 20000]);
    verifyEqual(testCase, ratio(1), 1, 'AbsTol', 1e-14);
    verifyTrue(testCase, all(diff(ratio) < 0));
    % Long blocks: ratio -> gamma_0/(C(0) B); for CPR gamma_0/(C(0) N_CD) -> 5/7 (paper).
    verifyEqual(testCase, ratio(end), asymptote(end), 'RelTol', 2e-2);
    verifyEqual(testCase, asymptote(end)*20000/(cfg.CD_memory + 1), 5/7, 'RelTol', 2e-2);
end

function test_normalized_and_tracking_mean_distortion_power(testCase)
    verifyEqual(testCase, eepn.theory.normalized_mean_distortion_power([0 1]), [1/6 1/15], 'RelTol', 1e-14);
    % 3/(2 pi) int_0^inf j_1(x)^2/x^2 dx = 3/(2 pi) pi/15 = 1/10: tracking falls from 1/6 (CPR) to 1/15 (TR).
    verifyEqual(testCase, eepn.theory.tracking_mean_distortion_power([1e-6 1e3]), [1/6 1/15], 'RelTol', 1e-4);
end

function test_fdpe_component_psd(testCase)
    % The PSD integrates to the variance c(0); for N_CD >> 1 it approaches the continuum form.
    N_CD = 401; T_sym = 1; sigma2_ph = 1; tau_CD = N_CD*T_sym;
    basis = eepn.theory.orthonormal_polynomial_basis(N_CD, 2);
    nu = linspace(-0.5, 0.5, 20001).';
    [psd, autocovariance] = eepn.theory.fdpe_component_psd(sigma2_ph, basis, [1 2], nu, T_sym);
    verifyEqual(testCase, trapz(nu, psd), autocovariance(1, :), 'RelTol', 1e-6);
    nu_low = (0.2:0.2:2).'/tau_CD;
    continuum = eepn.theory.fdpe_component_continuum_psd(1, nu_low, tau_CD, sigma2_ph/(2*pi*T_sym));
    verifyEqual(testCase, eepn.theory.fdpe_component_psd(sigma2_ph, basis, 1, nu_low, T_sym), continuum, 'RelTol', 2e-2);
end
