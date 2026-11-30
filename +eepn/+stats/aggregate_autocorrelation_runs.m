function summary = aggregate_autocorrelation_runs(raw_acf, run_means)
%AGGREGATE_AUTOCORRELATION_RUNS Mean and 95 % confidence band of ACF estimates over independent runs.
%   summary = eepn.stats.aggregate_autocorrelation_runs(raw_acf, run_means)
%   raw_acf    [run x lag] raw ACF estimates of eepn.stats.autocorrelation_estimate
%   run_means  [run x 1] sample mean of each run
%   The band uses the Student-t quantile, since the number of runs is small. The autocovariance
%   C = raw_acf - m_r^2 subtracts each run's own mean m_r: the raw ACF of a run is dominated by a
%   common level error (its own mean estimate), and the per-run subtraction removes that common
%   mode at the cost of a bias of about -Var(m_r) (about 1 % of C(0) or less).
%
%   summary.raw_mean, raw_se, raw_ci   mean, standard error and CI half-width of the raw ACF
%   summary.cov_mean                   mean autocovariance
%   summary.rho_mean, rho_ci           mean and CI half-width of rho = C/C(0)
%   summary.pooled_mean, M, tq         pooled mean, number of runs, t quantile

    M = size(raw_acf, 1);
    if M < 2
        error('eepn:stats:tooFewRuns', 'Need at least two runs for a confidence band (got %d).', M);
    end
    autocovariance = raw_acf - run_means.^2;
    rho = autocovariance./autocovariance(:, 1);
    tq = tinv(0.975, M - 1);

    summary.M = M;
    summary.pooled_mean = mean(run_means);
    summary.tq = tq;
    summary.raw_mean = mean(raw_acf, 1);
    summary.raw_se = std(raw_acf, 0, 1)/sqrt(M);
    summary.raw_ci = tq*summary.raw_se;
    summary.cov_mean = mean(autocovariance, 1);
    summary.rho_mean = mean(rho, 1);
    summary.rho_ci = tq*std(rho, 0, 1)/sqrt(M);
end
