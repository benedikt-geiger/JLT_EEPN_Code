function stats = block_distortion_power_statistics(cfg, schemes, block_lengths, num_ccdf_lengths, seed, thresholds)
%BLOCK_DISTORTION_POWER_STATISTICS One LO phase path: statistics of the block-averaged EEPN distortion power (TGN model).
%   stats = eepn.sim.block_distortion_power_statistics(cfg, schemes, block_lengths, num_ccdf_lengths, seed, thresholds)
%   draws one LO phase path (rng(seed)), computes the EEPN distortion power of the TGN model
%   (eepn.theory.model_distortion_power, plus cfg.system_noise_power) for every scheme, and averages
%   it over non-overlapping blocks of every length B in block_lengths (B = 1: no averaging), i.e.
%   the block-averaged EEPN distortion power sigma2bar_EEPN,l(B).
%   stats.counts  [threshold x scheme x num_ccdf_lengths] exceedance counts for the first
%                 num_ccdf_lengths block lengths; thresholds is [threshold x scheme]
%   stats.n, stats.s1, stats.s2  [scheme x block length] count, sum and sum of squares

    rng(seed);
    num_schemes = numel(schemes);
    num_lengths = numel(block_lengths);
    discard = cfg.discard_symbols_analysis;
    Rx_phi = cumsum(sqrt(cfg.sigma2_LO)*randn(cfg.num_transmission_symbols*cfg.oversampling_factor, 1)) + 2*pi*rand(1);

    stats.counts = zeros(size(thresholds, 1), num_schemes, num_ccdf_lengths);
    stats.n = zeros(num_schemes, num_lengths);
    stats.s1 = zeros(num_schemes, num_lengths);
    stats.s2 = zeros(num_schemes, num_lengths);
    for s = 1:num_schemes
        distortion_power = eepn.theory.model_distortion_power(Rx_phi, cfg, schemes{s});
        distortion_power = cfg.system_noise_power + distortion_power(discard+1:end-discard);
        for j = 1:num_lengths
            B = block_lengths(j);
            num_blocks = floor(numel(distortion_power)/B);
            block_average = mean(reshape(distortion_power(1:num_blocks*B), B, num_blocks), 1).';
            if j <= num_ccdf_lengths
                stats.counts(:, s, j) = eepn.stats.count_exceedances(block_average, thresholds(:, s));
            end
            stats.n(s, j) = numel(block_average);
            stats.s1(s, j) = sum(block_average);
            stats.s2(s, j) = sum(block_average.^2);
        end
    end
end
