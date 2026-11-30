function [acf, sample_mean] = autocorrelation_estimate(x, lags)
%AUTOCORRELATION_ESTIMATE Raw (not mean-removed) ACF estimate of a sequence.
%   [acf, sample_mean] = eepn.stats.autocorrelation_estimate(x, lags) returns, for each lag d,
%   the mean of x(l)*x(l+d) over all numel(x)-d overlapping pairs (row vector), and the sample mean.

    x = x(:);
    acf = zeros(1, numel(lags));
    for k = 1:numel(lags)
        d = lags(k);
        % Inner product instead of mean(x(1+d:end).*x(1:end-d)) avoids a temporary of the full length.
        acf(k) = (x(1+d:end)'*x(1:end-d))/(numel(x) - d);
    end
    sample_mean = mean(x);
end
