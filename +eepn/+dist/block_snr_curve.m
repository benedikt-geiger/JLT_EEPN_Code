function [snr_cdf_curve, snr_summary_dB, check] = block_snr_curve(weights, noise_power, B, num_points)
%BLOCK_SNR_CURVE Distribution of the block SNR with EEPN and AWGN (paper eq:awgn:superposition).
%   [snr_cdf_curve, snr_summary_dB, check] = eepn.dist.block_snr_curve(weights, noise_power, B, num_points)
%   The block-averaged error power is X = sum_i weights(i)*chi2_1 + noise_power/(2B)*chi2_2B, with
%   the eigenvalues of the block Gram matrix (absolute power) as weights; weights = [] gives AWGN
%   only. The distribution follows from the FFT inversion of the characteristic function on
%   num_points grid points.
%
%   snr_cdf_curve   [SNR in dB, CDF of the block SNR], about 600 points for plotting and export
%   snr_summary_dB  [mean SNR, SNR at CDF 1e-3, SNR at CDF 1e-4], mean SNR = -10*log10(E{X})
%   check           [probability mass, relative error of the mean] of the numerical PDF

    mean_power = sum(weights) + noise_power;
    eepn_variance = 2*sum(weights.^2);
    std_power = sqrt(eepn_variance + noise_power^2/B);
    x_start = max(0, mean_power - 10*std_power);
    x_end = mean_power + 45*sqrt(eepn_variance) + 10*std_power;   % EEPN tail is much heavier than AWGN

    [x, t, dx] = eepn.dist.inversion_grid(x_start, x_end, num_points);
    log_cf_noise = -B*log(1 - 1i*(noise_power/B)*t);
    log_cf = log_cf_noise + eepn.dist.generalized_chi2_log_cf(weights, t);
    pdf = eepn.dist.pdf_from_log_characteristic_function(log_cf, t, x_start);
    ccdf = eepn.dist.ccdf_from_pdf(pdf, dx);   % Pr{power > x} = Pr{SNR < -10*log10(x)}

    check = [sum(pdf)*dx, sum(x.*pdf)*dx/mean_power - 1];
    snr_summary_dB = -10*log10([mean_power, ...
                                eepn.dist.quantile_from_ccdf(x, ccdf, 1e-3), ...
                                eepn.dist.quantile_from_ccdf(x, ccdf, 1e-4)]);

    keep = find(ccdf > 1e-8 & ccdf < 1 - 1e-6);
    keep = keep(unique(round(linspace(1, numel(keep), 600))));
    snr_cdf_curve = flipud([-10*log10(x(keep)), ccdf(keep)]);
end
