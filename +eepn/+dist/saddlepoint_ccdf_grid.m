function [thresholds, ccdf, mean_power, variance] = saddlepoint_ccdf_grid(lambda, cfg, num_points, target_depth, start_fraction)
%SADDLEPOINT_CCDF_GRID Threshold grid down to a target CCDF depth and the saddlepoint CCDF on it.
%   [thresholds, ccdf, mean_power, variance] = eepn.dist.saddlepoint_ccdf_grid(lambda, cfg, num_points, target_depth, start_fraction)
%   returns num_points equidistant thresholds (column) from start_fraction*mean to the power where
%   the saddlepoint CCDF of the EEPN distortion power falls to target_depth (within about 1 %),
%   and the CCDF on them (NaN where the saddlepoint approximation fails). The grid depends only on
%   the theory, so Monte Carlo counts of all replications can be taken on the same thresholds.
%   lambda are the unscaled eigenvalues; mean_power and variance follow from calculate_theoretical_moments.

    [mean_power, variance] = calculate_theoretical_moments(lambda, cfg);
    ccdf_at = @(threshold) eepn.dist.distortion_power_ccdf(threshold, lambda, cfg);

    % Double the end point until the CCDF is below the target, then bisect (in log scale) to 1 %.
    upper = mean_power + 10*sqrt(variance);
    while ccdf_at(upper) > target_depth
        upper = upper*2;
    end
    lower = upper/2;
    while upper/lower > 1.01
        middle = sqrt(lower*upper);
        if ccdf_at(middle) > target_depth
            lower = middle;
        else
            upper = middle;
        end
    end

    thresholds = linspace(start_fraction*mean_power, upper, num_points).';
    ccdf = zeros(num_points, 1);
    for g = 1:num_points
        ccdf(g) = ccdf_at(thresholds(g));
    end
end
