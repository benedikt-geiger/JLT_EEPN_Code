function tests = test_dist
%TEST_DIST Tests of eepn.dist with distributions that have closed forms.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(fileparts(mfilename('fullpath')))));
end

function test_fft_inversion_of_chi2(testCase)
    % chi2_8 = Gamma distribution with shape 4 and scale 2. Its PDF vanishes smoothly at x = 0, like
    % the EEPN distortion power; a PDF with a jump (e.g. chi2_2) would ring after the FFT inversion.
    [x, t, dx] = eepn.dist.inversion_grid(0, 80, 2^14);
    log_cf = eepn.dist.generalized_chi2_log_cf(ones(8, 1), t);
    pdf = eepn.dist.pdf_from_log_characteristic_function(log_cf, t, 0);
    ccdf = eepn.dist.ccdf_from_pdf(pdf, dx);
    inner = x > 1 & x < 30;
    verifyEqual(testCase, pdf(inner), gampdf(x(inner), 4, 2), 'RelTol', 1e-6);
    verifyEqual(testCase, ccdf(inner), gammainc(x(inner)/2, 4, 'upper'), 'RelTol', 1e-2);
    verifyEqual(testCase, eepn.dist.quantile_from_ccdf(x, ccdf, 1e-3), 2*gammaincinv(1e-3, 4, 'upper'), 'RelTol', 1e-3);
end

function test_quantile_ignores_invalid_points(testCase)
    x = (1:6).';
    ccdf = [1; 0.5; NaN; 0.1; 0; 0.01];
    % Without the NaN and 0 entries, 0.1 -> 0.01 is crossed between x = 4 and x = 6.
    expected = 4 + 2*(log(0.1) - log(0.05))/(log(0.1) - log(0.01));
    verifyEqual(testCase, eepn.dist.quantile_from_ccdf(x, ccdf, 0.05), expected, 'RelTol', 1e-12);
    verifyTrue(testCase, isnan(eepn.dist.quantile_from_ccdf(x, ccdf, 1e-3)));
end

function test_exceedance_counts_of_exponential(testCase)
    rng(3);
    thresholds = [1; 2; 4; 8];
    num_samples = 2e5;
    counts = eepn.dist.generalized_chi2_exceedance_counts([1 1], 1, 0, num_samples, thresholds, 5e4);
    verifyEqual(testCase, counts/num_samples, exp(-thresholds/2), 'RelTol', 0.05);
end

function test_compound_ccdf_with_exponential_mixing(testCase)
    % sigma_ph^2 = 1 and S = chi2_2 (mean 2): Pr{|e|^2 > x} = E{exp(-x/S)} = sqrt(2x)*K_1(sqrt(2x)).
    cfg.linewidth = 1/(2*pi);
    cfg.symbol_rate = 1;
    z = [0 0.1 0.5 1 2 4].';
    x = 2*z;
    expected = sqrt(2*x).*besselk(1, sqrt(2*x));
    expected(1) = 1;
    verifyEqual(testCase, eepn.dist.compound_error_power_ccdf(z, [1 1], 2, cfg), expected, 'RelTol', 2e-2);
end

function test_distortion_power_ccdf(testCase)
    cfg.linewidth = 1/(2*pi);
    cfg.symbol_rate = 1;
    verifyEqual(testCase, eepn.dist.distortion_power_ccdf(4, [1 1], cfg), calculate_theoretical_ccdf(4, [1 1], cfg));
end

function test_block_snr_curve_awgn_only(testCase)
    noise_power = 0.05; B = 1000;
    [snr_cdf_curve, snr_summary_dB, check] = eepn.dist.block_snr_curve([], noise_power, B, 2^14);
    verifyEqual(testCase, snr_summary_dB(1), -10*log10(noise_power), 'AbsTol', 1e-12);
    % Pr{power > q} = 1e-3 for the Gamma distribution with shape B and scale noise_power/B.
    q = gammaincinv(1e-3, B, 'upper')*noise_power/B;
    verifyEqual(testCase, snr_summary_dB(2), -10*log10(q), 'AbsTol', 1e-3);
    verifyEqual(testCase, check(1), 1, 'AbsTol', 1e-6);
    verifyTrue(testCase, issorted(snr_cdf_curve(:, 1)));
end
