function curve = pooled_ccdf(counts_per_run, samples_per_run, num_bootstrap, min_hit_runs)
%POOLED_CCDF CCDF pooled over independent runs with a bootstrap confidence band.
%   curve = eepn.stats.pooled_ccdf(counts_per_run, samples_per_run, num_bootstrap, min_hit_runs)
%   counts_per_run   [run x threshold] exceedance counts (eepn.stats.count_exceedances)
%   samples_per_run  [run x 1] number of samples of each run
%   curve.ccdf       pooled CCDF = total counts / total samples (column)
%   curve.ccdf_lo, curve.ccdf_hi  5th/95th percentile over num_bootstrap resamples of the runs
%   curve.reliable   true where at least min_hit_runs runs contain an exceedance
%   The band resamples whole runs: percentiles of the per-run CCDFs would drop to 0 as soon as one
%   run has no exceedance, which would cap the depth at the length of a single run.

    resample_weights = eepn.stats.bootstrap_resample_weights(size(counts_per_run, 1), num_bootstrap);
    samples_per_run = samples_per_run(:);
    curve.ccdf = sum(counts_per_run, 1).'/sum(samples_per_run);
    ccdf_resampled = (resample_weights*counts_per_run)./(resample_weights*samples_per_run);
    curve.ccdf_lo = eepn.stats.percentile_across_runs(ccdf_resampled, 5);
    curve.ccdf_hi = eepn.stats.percentile_across_runs(ccdf_resampled, 95);
    curve.reliable = sum(counts_per_run > 0, 1).' >= min_hit_runs;
end
