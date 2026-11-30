function counts = count_exceedances(samples, thresholds)
%COUNT_EXCEEDANCES Number of samples at or above each of the increasing thresholds.
%   counts = eepn.stats.count_exceedances(samples, thresholds) returns a column vector with one
%   count per threshold. Callers accumulate the counts over replications and divide by the pooled
%   number of samples for the CCDF; for continuous samples, ">=" and ">" give the same CCDF.

    edges = [-inf; thresholds(:); inf];
    bin_counts = histcounts(samples(:), edges);
    % Bin k+1 holds the samples in [threshold_k, threshold_{k+1}).
    counts_from_top = cumsum(bin_counts, 'reverse');
    counts = counts_from_top(2:end).';
end
