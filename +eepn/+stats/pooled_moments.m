function moments = pooled_moments(samples_per_run, sum_per_run, sum_of_squares_per_run, num_bootstrap)
%POOLED_MOMENTS Mean, variance and variance ratio pooled over independent runs, with bootstrap bands.
%   moments = eepn.stats.pooled_moments(samples_per_run, sum_per_run, sum_of_squares_per_run, num_bootstrap)
%   All inputs are [run x case] (e.g. one column per block length). Each output field is
%   [case x 3] = [estimate, 5th percentile, 95th percentile] over num_bootstrap resamples of the runs:
%   moments.mean, moments.variance, and moments.variance_ratio = variance / variance of case 1.

    resample_weights = eepn.stats.bootstrap_resample_weights(size(samples_per_run, 1), num_bootstrap);
    pooled_mean = @(n, s1) s1./n;
    pooled_variance = @(n, s1, s2) (s2 - s1.^2./n)./(n - 1);

    n = sum(samples_per_run, 1);
    s1 = sum(sum_per_run, 1);
    s2 = sum(sum_of_squares_per_run, 1);
    mean_estimate = pooled_mean(n, s1);
    variance_estimate = pooled_variance(n, s1, s2);

    n_resampled = resample_weights*samples_per_run;
    s1_resampled = resample_weights*sum_per_run;
    s2_resampled = resample_weights*sum_of_squares_per_run;
    mean_resampled = pooled_mean(n_resampled, s1_resampled);
    variance_resampled = pooled_variance(n_resampled, s1_resampled, s2_resampled);
    ratio_resampled = variance_resampled./variance_resampled(:, 1);

    with_band = @(estimate, resampled) [estimate(:), eepn.stats.percentile_across_runs(resampled, 5), ...
                                        eepn.stats.percentile_across_runs(resampled, 95)];
    moments.mean = with_band(mean_estimate, mean_resampled);
    moments.variance = with_band(variance_estimate, variance_resampled);
    moments.variance_ratio = with_band(variance_estimate/variance_estimate(1), ratio_resampled);
end
