function ccdf = distortion_power_ccdf(threshold, lambda, cfg)
%DISTORTION_POWER_CCDF Saddlepoint CCDF of the EEPN distortion power, NaN where it is undefined.
%   ccdf = eepn.dist.distortion_power_ccdf(threshold, lambda, cfg) evaluates
%   calculate_theoretical_ccdf at one threshold. Far in the tails, the saddlepoint root search
%   fails or the approximation is not finite; both cases return NaN instead of an error.

    try
        ccdf = calculate_theoretical_ccdf(threshold, lambda, cfg);
    catch
        ccdf = NaN;
        return
    end
    if ~isfinite(ccdf)
        ccdf = NaN;
    end
end
