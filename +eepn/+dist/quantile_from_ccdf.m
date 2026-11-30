function x_level = quantile_from_ccdf(x, ccdf, level)
%QUANTILE_FROM_CCDF Power at which a non-increasing CCDF falls to a given level.
%   x_level = eepn.dist.quantile_from_ccdf(x, ccdf, level) returns NaN if the CCDF does not
%   cross the level inside x. Points with CCDF <= 0 or NaN (tail not reached, unreliable
%   simulation bins, failed saddlepoint) are ignored. The interpolation is linear in log(ccdf),
%   since CCDFs are compared over several decades.

    valid = isfinite(ccdf) & ccdf > 0;
    x = x(valid);
    ccdf = ccdf(valid);

    last_above = find(ccdf >= level, 1, 'last');
    if isempty(last_above) || last_above == numel(x)
        x_level = NaN;
        return
    end
    i = last_above;
    x_level = x(i) + (x(i+1) - x(i))*(log(ccdf(i)) - log(level))/(log(ccdf(i)) - log(ccdf(i+1)));
end
