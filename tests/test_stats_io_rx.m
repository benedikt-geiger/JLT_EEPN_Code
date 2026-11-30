function tests = test_stats_io_rx
%TEST_STATS_IO_RX Tests of eepn.stats, eepn.io and eepn.rx.hard_decision.
%   The receiver chains (eepn.rx.blind_*) and eepn.sim run inside the smoke runs of the paper
%   scripts that call them.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(fileparts(mfilename('fullpath')))));
end

function test_count_exceedances(testCase)
    samples = randn(RandStream('mt19937ar', 'Seed', 2), 1000, 1);
    thresholds = [-1; 0; 0.5; 2];
    expected = arrayfun(@(t) sum(samples >= t), thresholds);
    verifyEqual(testCase, eepn.stats.count_exceedances(samples, thresholds), expected);
end

function test_percentile_across_runs(testCase)
    values = [4 40; 1 10; 3 30; 2 20];
    verifyEqual(testCase, eepn.stats.percentile_across_runs(values, 50), [2.5; 25]);
    verifyEqual(testCase, eepn.stats.percentile_across_runs(values, 0), [1; 10]);
    verifyEqual(testCase, eepn.stats.percentile_across_runs(values, 100), [4; 40]);
    verifyEqual(testCase, eepn.stats.percentile_across_runs([5 6], 5), [5; 6]);
end

function test_autocorrelation_estimate(testCase)
    x = [1; 2; 3; 4];
    [acf, sample_mean] = eepn.stats.autocorrelation_estimate(x, [0 1 3]);
    verifyEqual(testCase, acf, [(1 + 4 + 9 + 16)/4, (2 + 6 + 12)/3, 4/1]);
    verifyEqual(testCase, sample_mean, 2.5);
end

function test_aggregate_autocorrelation_runs(testCase)
    raw_acf = [2 1.5 1.2; 2.2 1.6 1.1; 1.9 1.4 1.0];
    run_means = [1; 1.1; 0.9];
    summary = eepn.stats.aggregate_autocorrelation_runs(raw_acf, run_means);
    autocovariance = raw_acf - run_means.^2;
    verifyEqual(testCase, summary.cov_mean, mean(autocovariance, 1), 'AbsTol', 1e-15);
    verifyEqual(testCase, summary.rho_mean(1), 1, 'AbsTol', 1e-15);
    verifyEqual(testCase, summary.raw_ci, tinv(0.975, 2)*std(raw_acf, 0, 1)/sqrt(3), 'AbsTol', 1e-15);
    verifyError(testCase, @() eepn.stats.aggregate_autocorrelation_runs(raw_acf(1, :), 1), 'eepn:stats:tooFewRuns');
end

function test_log_binned_welch_psd_of_white_noise(testCase)
    % White noise with variance 1 at R_sym has the flat two-sided PSD 1/R_sym.
    R_sym = 1e9; tau_CD = 1e-7; nfft = 2^12;
    sequence = randn(RandStream('mt19937ar', 'Seed', 4), 2^18, 1);
    bin_edges = logspace(0, log10(40), 21);
    bin_centers = sqrt(bin_edges(1:end-1).*bin_edges(2:end));
    psd = eepn.stats.log_binned_welch_psd(sequence, hann(nfft), nfft/2, nfft, R_sym, tau_CD, bin_edges, bin_centers);
    verifyEqual(testCase, mean(psd)*R_sym, 1, 'RelTol', 0.05);
end

function test_write_csv_roundtrip(testCase)
    file_path = [tempname '.csv'];
    cleanup = onCleanup(@() delete(file_path));
    values = [1 2.5; 3 NaN; 1e-12 123456789];
    eepn.io.write_csv(file_path, 'First,Second', values);
    lines = readlines(file_path);
    verifyEqual(testCase, lines(1), "First,Second");
    verifyEqual(testCase, readmatrix(file_path, 'NumHeaderLines', 1), values, 'RelTol', 1e-9);
end

function test_hard_decision(testCase)
    mod_order = 16;
    symbols = qammod((0:mod_order-1).', mod_order, 'UnitAveragePower', true);
    noisy = symbols + 0.05*(1 + 1j);
    verifyEqual(testCase, eepn.rx.hard_decision(noisy, mod_order), symbols, 'AbsTol', 1e-12);
end
