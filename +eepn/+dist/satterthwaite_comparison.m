function comparison = satterthwaite_comparison(weights, awgn_ratio, B, num_points)
%SATTERTHWAITE_COMPARISON Exact and Satterthwaite distributions of the block-averaged power with AWGN.
%   comparison = eepn.dist.satterthwaite_comparison(weights, awgn_ratio, B, num_points)
%   EEPN part X = sum_i weights(i)*chi2_1 with mean m (weights from eepn.theory.block_eigenvalues),
%   AWGN part Y = Gamma(shape B, scale s*m/B) with s = awgn_ratio (s = 0: EEPN only), independent.
%   All distributions of the total X + Y are evaluated on one grid of num_points powers:
%     exact      characteristic-function product (convolution of the PDFs), FFT inversion
%     satt_sum   Satterthwaite on the total: Gamma with the total mean and variance
%     satt_conv  Satterthwaite on X only, Gamma(B_eff, m/B_eff), convolved with the exact Y
%     awgn       AWGN only with the same total mean and B samples, Gamma(B, mean/B)
%
%   comparison.x, dx              power grid and its spacing
%   comparison.mean_power         E{X + Y};  comparison.std_power  its standard deviation
%   comparison.Beff_eepn          B_eff = m^2/Var{X};  comparison.Beff_total  same for X + Y
%   comparison.pdf_<curve>, ccdf_<curve>  for <curve> = exact, satt_sum, satt_conv, awgn

    eepn_mean = sum(weights);
    eepn_variance = 2*sum(weights.^2);
    Beff_eepn = eepn_mean^2/eepn_variance;
    noise_power = awgn_ratio*eepn_mean;
    mean_power = eepn_mean + noise_power;
    total_variance = eepn_variance + noise_power^2/B;
    std_power = sqrt(total_variance);

    % The EEPN tail is much heavier than the Gaussian-like AWGN tail.
    x_start = max(0, mean_power - 10*std_power);
    x_end = mean_power + 45*sqrt(eepn_variance) + 10*std_power;
    [x, t, dx] = eepn.dist.inversion_grid(x_start, x_end, num_points);

    log_cf_awgn = 0;
    if awgn_ratio > 0
        log_cf_awgn = -B*log(1 - 1i*(noise_power/B)*t);
    end
    log_cf_eepn = eepn.dist.generalized_chi2_log_cf(weights, t);
    log_cf_satt_eepn = -Beff_eepn*log(1 - 1i*(eepn_mean/Beff_eepn)*t);
    pdf_exact = eepn.dist.pdf_from_log_characteristic_function(log_cf_eepn + log_cf_awgn, t, x_start);
    pdf_satt_conv = eepn.dist.pdf_from_log_characteristic_function(log_cf_satt_eepn + log_cf_awgn, t, x_start);

    shape_total = mean_power^2/total_variance;
    scale_total = total_variance/mean_power;

    comparison.x = x;
    comparison.dx = dx;
    comparison.mean_power = mean_power;
    comparison.std_power = std_power;
    comparison.Beff_eepn = Beff_eepn;
    comparison.Beff_total = shape_total;
    comparison.pdf_exact = pdf_exact;
    comparison.ccdf_exact = eepn.dist.ccdf_from_pdf(pdf_exact, dx);
    comparison.pdf_satt_sum = gampdf(x, shape_total, scale_total);
    comparison.ccdf_satt_sum = gammainc(x/scale_total, shape_total, 'upper');
    comparison.pdf_satt_conv = pdf_satt_conv;
    comparison.ccdf_satt_conv = eepn.dist.ccdf_from_pdf(pdf_satt_conv, dx);
    comparison.pdf_awgn = gampdf(x, B, mean_power/B);
    comparison.ccdf_awgn = gammainc(x/(mean_power/B), B, 'upper');
end
