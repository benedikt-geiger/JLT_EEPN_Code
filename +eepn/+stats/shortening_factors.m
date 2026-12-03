function [factors, rho_total, rho_slow] = shortening_factors(x, max_lag, sum_lag, fit_lags)
%SHORTENING_FACTORS Shortening factors (correlation times) of a sequence with a narrow peak at lag 0.
%   [factors, rho_total, rho_slow] = eepn.stats.shortening_factors(x, max_lag, sum_lag, fit_lags)
%   estimates the autocovariance C_tot(dl), dl = 0..max_lag, of x (mean removed, FFT, unbiased
%   normalization 1/(n-dl)) and its slow part C_slow: C_tot for dl >= fit_lags(1), below a quadratic
%   fit of C_tot over fit_lags extrapolated to dl = 0 (removes a narrow peak, e.g. the ACF J(dl) of
%   the data-induced fluctuation of the instantaneous EEPN error power).
%   factors = [SF_slow, fraction_slow, SF_total] with SF = sum_{|dl| <= sum_lag} C(dl)/C(0)
%   (shortening factor 1 + 2 sum rho; for |e_l|^2, SF_slow is the correlation time gamma_0),
%   fraction_slow = C_slow(0)/C_tot(0). rho_total and rho_slow are C_tot/C_tot(0), C_slow/C_slow(0)
%   (columns, lags 0..max_lag).

    if sum_lag > max_lag || fit_lags(end) > max_lag
        error('eepn:stats:lagRange', 'sum_lag and fit_lags must not exceed max_lag.');
    end
    x = x(:) - mean(x);
    n = numel(x);
    spectrum = fft(x, 2^nextpow2(n + max_lag + 1));   % zero padding: linear, not cyclic, correlation
    autocovariance = real(ifft(abs(spectrum).^2));
    autocovariance = autocovariance(1:max_lag+1)./(n - (0:max_lag).');

    slow_fit = polyfit(fit_lags, autocovariance(fit_lags+1).', 2);
    autocovariance_slow = autocovariance;
    autocovariance_slow(1:fit_lags(1)) = polyval(slow_fit, 0:fit_lags(1)-1);

    two_sided_sum = @(c) c(1) + 2*sum(c(2:sum_lag+1));
    factors = [two_sided_sum(autocovariance_slow)/autocovariance_slow(1), ...
               autocovariance_slow(1)/autocovariance(1), ...
               two_sided_sum(autocovariance)/autocovariance(1)];
    rho_total = autocovariance/autocovariance(1);
    rho_slow = autocovariance_slow/autocovariance_slow(1);
end
