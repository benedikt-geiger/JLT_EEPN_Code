function ccdf = calculate_theoretical_ccdf(power_values, lambda, cfg)
%CALCULATE_THEORETICAL_CCDF Theoretical CCDF of the instantaneous EEPN
%distortion power, modeled as a generalized chi-square distribution
%(weighted sum of independent central chi-square(1) variables) and
%evaluated via the Lugannani-Rice saddlepoint approximation.
%   power_values: grid of distortion-power values (x-axis) to evaluate.
%   lambda: unscaled eigenvalues of the quadratic form, from one of
%   calculate_theoretical_eigenvalues_CPR.m,
%   calculate_theoretical_eigenvalues_LO_phase_cancellation.m or
%   calculate_theoretical_eigenvalues_compensation.m.
%   cfg.linewidth and cfg.symbol_rate set the Wiener increment variance
%   at the symbol rate (not cfg.sigma2_LO, which is scaled by
%   cfg.oversampling_factor for the oversampled phase-noise realization).
%   System noise power is not added; the theoretical model covers only
%   the EEPN distortion power, consistent with the reference derivation.

    sigma2_LO_symbol_rate = 2*pi*cfg.linewidth/cfg.symbol_rate;
    lambdas = lambda * sigma2_LO_symbol_rate;
    df = 1;

    K_t = @(t, lambdas, df) -df/2 * sum(log(1 - 2*lambdas*t));
    K_dt = @(t, lambdas, df) df * sum(lambdas ./ (1 - 2*lambdas*t));
    K_ddt = @(t, lambdas, df) df * 2 * sum(lambdas.^2 ./ (1 - 2*lambdas*t).^2);

    cdf = zeros(size(power_values));
    for i = 1:numel(power_values)
        cdf(i) = saddlepoint_cdf(power_values(i), lambdas, K_t, K_dt, K_ddt, df);
    end
    ccdf = 1 - cdf;
end

function p = saddlepoint_cdf(x, lambdas, K_t, K_dt, K_ddt, df)
%SADDLEPOINT_CDF Lugannani-Rice saddlepoint approximation of the CDF of
%a weighted sum of independent central chi-square(df) variables at x.
    max_t = 1 / (2 * max(lambdas));

    func = @(t) K_dt(t, lambdas, df) - x;
    s = fzero(func, [-1e10, max_t - 0.0001]);

    w = sign(s) * sqrt(2 * (s*x - K_t(s, lambdas, df)));
    u = s * sqrt(K_ddt(s, lambdas, df));

    p = normcdf(w) + normpdf(w) * (1/w - 1/u);
end
