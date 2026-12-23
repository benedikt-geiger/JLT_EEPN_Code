function tests = test_stats_io_rx
%TEST_STATS_IO_RX Tests of eepn.stats, eepn.io, eepn.rx.hard_decision and eepn.sim.run_replications.
%   The receiver chains (eepn.rx.blind_*) and the replication bodies in eepn.sim run inside the
%   smoke runs of the paper scripts that call them.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(fileparts(mfilename('fullpath')))));
end

function test_pooled_moments(testCase)
    rng(6);
    samples = randn(1000, 5) + 3;               % 5 runs of 1000 samples, one case
    n = 1000*ones(5, 2); s1 = [sum(samples, 1).', 2*sum(samples, 1).']; s2 = [sum(samples.^2, 1).', 4*sum(samples.^2, 1).'];
    moments = eepn.stats.pooled_moments(n, s1, s2, 200);
    verifyEqual(testCase, moments.mean(1, 1), mean(samples(:)), 'RelTol', 1e-12);
    verifyEqual(testCase, moments.variance(1, 1), var(samples(:)), 'RelTol', 1e-12);
    verifyEqual(testCase, moments.variance_ratio(:, 1), [1; 4], 'RelTol', 1e-12);   % case 2 = 2 x samples
    verifyTrue(testCase, all(moments.mean(:, 2) <= moments.mean(:, 1) & moments.mean(:, 1) <= moments.mean(:, 3)));
end

function test_snr_confidence_interval(testCase)
    power = [1 2 3; 2 2 2].*[1e-3; 1e-2];         % two cases, three runs along dimension 2
    [snr, low, high] = eepn.stats.snr_confidence_interval(power, 2);
    verifyEqual(testCase, snr, -10*log10([2e-3; 2e-2]), 'AbsTol', 1e-12);
    half = tinv(0.975, 2)*1e-3/sqrt(3);             % std of [1 2 3]*1e-3 is 1e-3
    verifyEqual(testCase, low(1), -10*log10(2e-3 + half), 'AbsTol', 1e-12);
    verifyEqual(testCase, high(1), Inf);            % interval reaches below zero power
    verifyEqual(testCase, [low(2), high(2)], snr(2)*[1 1], 'AbsTol', 1e-12);   % no spread
    [snr_one, low_one] = eepn.stats.snr_confidence_interval(power(:, 1), 2);
    verifyEqual(testCase, low_one, snr_one);
end

function test_bootstrap_resample_weights(testCase)
    weights = eepn.stats.bootstrap_resample_weights(7, 50);
    verifySize(testCase, weights, [50 7]);
    verifyEqual(testCase, sum(weights, 2), 7*ones(50, 1));     % every resample draws 7 runs
    verifyEqual(testCase, eepn.stats.bootstrap_resample_weights(7, 50), weights);   % fixed seed
end

function test_block_average_and_log_bin_average(testCase)
    verifyEqual(testCase, eepn.stats.block_average((1:7).', 3), [2; 5]);
    verifyEqual(testCase, eepn.stats.block_average((1:7).', 3, 2), [2; 4; 6]);   % sliding blocks
    x = (1:10).';
    [centers, averages] = eepn.stats.log_bin_average(x, [x, 2*x], [1 3 30 100]);
    verifyEqual(testCase, centers, sqrt([3; 90]));             % the empty bin [30, 100) is dropped
    verifyEqual(testCase, averages, [1.5 3; 6.5 13]);
end

function test_histogram_pdf(testCase)
    [centers, pdf] = eepn.stats.histogram_pdf(randn(RandStream('mt19937ar', 'Seed', 7), 1e4, 1), 0.25);
    verifyEqual(testCase, sum(pdf)*0.25, 1, 'RelTol', 1e-12);
    verifyEqual(testCase, mod(centers(1) - 0.125, 0.25), 0, 'AbsTol', 1e-12);   % bins on multiples of the width
end

function test_receiver_code_mode(testCase)
    verifyEqual(testCase, eepn.rx.receiver_code_mode('genie'), 'phase_based');
    verifyEqual(testCase, eepn.rx.receiver_code_mode('blind'), 'blind');
    verifyError(testCase, @() eepn.rx.receiver_code_mode('ideal'), 'eepn:rx:unknownMode');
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

function test_pooled_ccdf(testCase)
    counts_per_run = [10 4 1 0; 12 5 0 0; 9 3 2 1];
    samples_per_run = [100; 120; 90];
    curve = eepn.stats.pooled_ccdf(counts_per_run, samples_per_run, 500, 2);
    verifyEqual(testCase, curve.ccdf, sum(counts_per_run, 1).'/310, 'AbsTol', 1e-15);
    verifyEqual(testCase, curve.reliable, [true; true; true; false]);
    verifyTrue(testCase, all(curve.ccdf_lo <= curve.ccdf + 1e-15 & curve.ccdf <= curve.ccdf_hi + 1e-15));
    % Fixed resampling seed: repeated calls give the same band.
    again = eepn.stats.pooled_ccdf(counts_per_run, samples_per_run, 500, 2);
    verifyEqual(testCase, again.ccdf_hi, curve.ccdf_hi);
end

function test_run_replications_stacks_results(testCase)
    replicate = @(seed) struct('counts', seed*[1; 2; 3], 'table', seed*ones(2, 3));
    stacked = eepn.sim.run_replications(replicate, 4, 0);
    verifySize(testCase, stacked.counts, [4 3]);
    verifyEqual(testCase, stacked.counts(3, :), [3 6 9]);
    verifySize(testCase, stacked.table, [4 2 3]);
    verifyEqual(testCase, squeeze(stacked.table(2, :, :)), 2*ones(2, 3));
end

function test_write_run_info(testCase)
    out_dir = tempname;
    mkdir(out_dir);
    cleanup = onCleanup(@() rmdir(out_dir, 's'));
    code_dir = fileparts(fileparts(mfilename('fullpath')));
    cfg = struct('mod_order', 16, 'CPR_mode', 'phase_based', 't', 1:1000);
    file_path = eepn.io.write_run_info(out_dir, fullfile(code_dir, 'Paper_Figures', 'some_script'), ...
        struct('M', 4), cfg, {'a.csv'}, struct('mean', 1.5));
    verifyEqual(testCase, file_path, fullfile(out_dir, 'run_info_some_script.json'));
    info = jsondecode(fileread(file_path));
    verifyEqual(testCase, info.script, 'Paper_Figures/some_script.m');
    verifyMatches(testCase, info.git_commit, '^[0-9a-f]{40}$');
    verifyEqual(testCase, info.parameters.M, 4);
    verifyEqual(testCase, info.cfg.CPR_mode, 'phase_based');
    verifyFalse(testCase, isfield(info.cfg, 't'));      % large arrays are left out
    verifyEqual(testCase, info.written_files, {'a.csv'});
    verifyEqual(testCase, info.summary.mean, 1.5);
end

function test_export_folder(testCase)
    project_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    paper_folder = fullfile(project_dir, 'eepn_jlt_shared', 'data', 'blocklength');
    verifyEqual(testCase, eepn.io.export_folder('blocklength'), paper_folder);
    verifyEqual(testCase, eepn.io.export_folder('blocklength', 'production'), paper_folder);
    verifyEqual(testCase, eepn.io.export_folder('blocklength', 'smoke'), fullfile(tempdir, 'blocklength_smoke'));
end

function test_compensate_rejects_unrealizable_cases(testCase)
    chain = struct('Rx', ones(10, 1), 'Tx', ones(10, 1), 'Rx_phi', zeros(20, 1), 'Rx_up', ones(20, 1));
    cfg = struct('oversampling_factor', 2);
    verifyError(testCase, @() eepn.rx.compensate(chain, cfg, 'LOPC', 'blind'), 'eepn:rx:loPhaseCancellationGenieOnly');
    verifyError(testCase, @() eepn.rx.compensate(chain, cfg, 'CPR', 'ideal'), 'eepn:rx:unknownMode');
    verifyEqual(testCase, eepn.rx.compensate(chain, cfg, 'LOPC', 'genie'), chain.Rx);   % zero phase: unchanged
end

function test_hard_decision(testCase)
    mod_order = 16;
    symbols = qammod((0:mod_order-1).', mod_order, 'UnitAveragePower', true);
    noisy = symbols + 0.05*(1 + 1j);
    verifyEqual(testCase, eepn.rx.hard_decision(noisy, mod_order), symbols, 'AbsTol', 1e-12);
end

function test_shortening_factors(testCase)
    % Slow part: moving average of white noise over W samples (triangular ACF, SF = W);
    % narrow peak: independent white noise of the same power (fraction 1/2, SF_total = (W+1)/2).
    stream = RandStream('mt19937ar', 'Seed', 8);
    W = 200; n = 2e6;
    slow = filter(ones(W, 1)/sqrt(W), 1, randn(stream, n + W, 1));
    x = slow(W+1:end) + randn(stream, n, 1);
    factors = eepn.stats.shortening_factors(x, 2*W, W, 20:100);
    verifyEqual(testCase, factors, [W, 1/2, (W + 1)/2], 'RelTol', 0.05);
    verifyError(testCase, @() eepn.stats.shortening_factors(x, W, 2*W, 20:100), 'eepn:stats:lagRange');
end

function test_fdpe_phase_estimate_offset_and_delay(testCase)
    % A constant phase offset gives a flat phase; a delay of one symbol gives the linear phase -2*pi*f/R_sym.
    rng(5);
    Q = 15; N_est = 8192;
    x = (sign(randn(3*N_est, 1)) + 1j*sign(randn(3*N_est, 1)))/sqrt(2);
    u = (-Q:Q).'/(2*Q+1);
    phase_offset = eepn.rx.fdpe_phase_estimate(exp(0.4j)*x, x, [1, N_est+1], N_est, Q);
    verifyEqual(testCase, phase_offset, 0.4*ones(2*Q+1, 2), 'AbsTol', 0.1);
    phase_delay = eepn.rx.fdpe_phase_estimate([0; x(1:end-1)], x, 1001, N_est, Q);
    verifyEqual(testCase, phase_delay, -2*pi*u, 'AbsTol', 0.1);
end
