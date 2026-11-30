function tests = test_sim
%TEST_SIM Tests of the Monte Carlo functions of eepn.sim against closed forms (small sizes).
%   The full-chain functions (instantaneous_error_power, distortion_power_statistics,
%   block_distortion_power_statistics, fdpe_component_welch_psd) run inside the smoke runs of the
%   paper scripts that call them.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(fileparts(mfilename('fullpath')))));
end

function test_shaped_qam_symbols(testCase)
    rng(4);
    [symbols, probabilities] = eepn.sim.shaped_qam_symbols(64, 5, 2e5);
    verifyEqual(testCase, -sum(probabilities.*log2(probabilities)), 5, 'AbsTol', 1e-9);   % entropy
    verifyEqual(testCase, mean(abs(symbols).^2), 1, 'RelTol', 1e-2);                     % unit mean power
    verifyNumElements(testCase, unique(symbols), 64);
end

function test_isi_weight_power_lo_phase_cancellation(testCase)
    % LO-PC closed form for N_CD >> 1: E{|Theta(0)|^2} = 1/12, E{|Theta(q)|^2} = 1/(2 pi^2 q^2) (in 2 pi Delta_nu tau_CD).
    rng(2);
    [weight_power, total_power] = eepn.sim.isi_weight_power(1e-4, 801, {'LOPC', 'CPR'}, 3, 4000, 500);
    verifyEqual(testCase, weight_power(:, 1), [1/12; 1./(2*pi^2*(1:3).^2).'], 'RelTol', 0.05);
    verifyEqual(testCase, total_power, [1/4 1/6], 'RelTol', 0.05);   % mean EEPN distortion power
end

function test_data_induced_acf_at_zero_lag(testCase)
    % For Gaussian symbols J(0) = E{sigma4} = E^2 + C(0) (paper); check against the exact moments.
    cfg.CD_memory = 200; cfg.linewidth = 1/(2*pi); cfg.symbol_rate = 1;   % sigma_ph^2 = 1
    rng(3);
    J = eepn.sim.data_induced_acf(1, cfg.CD_memory + 1, {'CPR'}, [0 5], 2000, 200);
    [C, mean_power] = eepn.theory.exact_autocovariance(cfg, 'CPR');
    % sigma4 is heavy-tailed: the Monte Carlo mean scatters by about 10 % (hence the control variate in the script).
    verifyEqual(testCase, J(1), mean_power^2 + C(1), 'RelTol', 0.25);
    verifyLessThan(testCase, J(2), J(1));
end

function test_block_averaged_cpr_distortion_power(testCase)
    % The block average keeps the mean (N_CD^2 - 1)/(6 N_CD) sigma_ph^2 of CPR.
    rng(5);
    N_CD = 101;
    % sigma2_EEPN,l is heavy-tailed and correlated over N_CD symbols: 4000 blocks give about 1 % accuracy.
    block_means = arrayfun(@(k) eepn.sim.block_averaged_cpr_distortion_power(1, N_CD, 200), 1:4000);
    verifyEqual(testCase, mean(block_means), (N_CD^2 - 1)/(6*N_CD), 'RelTol', 0.03);
end
