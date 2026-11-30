function weights = bootstrap_resample_weights(num_runs, num_bootstrap)
%BOOTSTRAP_RESAMPLE_WEIGHTS How often each run is drawn in each bootstrap resample of independent runs.
%   weights = eepn.stats.bootstrap_resample_weights(num_runs, num_bootstrap) returns a
%   [num_bootstrap x num_runs] matrix; row b counts how often run r is drawn when num_runs runs are
%   drawn with replacement. A resampled sum over runs is then weights*per_run_values. The draws use a
%   fixed seed, so all curves of a script share the same resamples and the bands are reproducible
%   without touching the global random stream.

    stream = RandStream('mt19937ar', 'Seed', 12345);
    weights = zeros(num_bootstrap, num_runs);
    for b = 1:num_bootstrap
        weights(b, :) = histcounts(randi(stream, num_runs, 1, num_runs), 0.5:1:num_runs+0.5);
    end
end
