function counts = generalized_chi2_exceedance_counts(weights, scale, offset, num_samples, thresholds, chunk_size)
%GENERALIZED_CHI2_EXCEEDANCE_COUNTS Monte Carlo counts of offset + scale*sum_i weights(i)*chi2_1 >= thresholds.
%   counts = eepn.dist.generalized_chi2_exceedance_counts(weights, scale, offset, num_samples,
%   thresholds, chunk_size) draws num_samples realizations in chunks of chunk_size (to bound the
%   memory of the num_samples x numel(weights) Gaussian matrix) and counts, per threshold, the
%   realizations at or above it. Typical use: weights = eigenvalues of Abar(B), scale = sigma_ph^2,
%   offset = noise power. Divide by num_samples for the CCDF.

    counts = zeros(size(thresholds));
    remaining = num_samples;
    while remaining > 0
        num_chunk = min(chunk_size, remaining);
        samples = offset + scale*((randn(num_chunk, numel(weights)).^2)*weights(:));
        counts = counts + eepn.stats.count_exceedances(samples, thresholds);
        remaining = remaining - num_chunk;
    end
end
