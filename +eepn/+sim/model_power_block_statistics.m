function stats = model_power_block_statistics(cfg, schemes, block_lengths, num_ccdf_lengths, seed, thresholds)
%MODEL_POWER_BLOCK_STATISTICS One LO phase path: moments and exceedance counts of the block-averaged model power.
%   stats = eepn.sim.model_power_block_statistics(cfg, schemes, block_lengths, num_ccdf_lengths, seed, thresholds)
%   draws one LO phase path (rng(seed)), computes the model power (EEPN distortion power plus
%   cfg.system_noise_power) for every scheme in schemes ('LO', 'CPR', 'TR'; 'TR' uses
%   calculate_EEPN_distortion_power_full_compensation with cfg.compensation_order), and averages
%   it over non-overlapping blocks of every length in block_lengths.
%
%   Index j = 1 is the instantaneous power (B = 1), j = 2.. the block lengths in block_lengths.
%   stats.counts  [threshold x scheme x (num_ccdf_lengths+1)] exceedance counts for j = 1 and the
%                 first num_ccdf_lengths block lengths; thresholds is [threshold x scheme]
%   stats.n, stats.s1, stats.s2  [scheme x (numel(block_lengths)+1)] count, sum, sum of squares

    rng(seed);
    num_schemes = numel(schemes);
    num_lengths = numel(block_lengths);
    discard = cfg.discard_symbols_analysis;
    Rx_phi = cumsum(sqrt(cfg.sigma2_LO)*randn(cfg.num_transmission_symbols*cfg.oversampling_factor, 1)) + 2*pi*rand(1);

    stats.counts = zeros(size(thresholds, 1), num_schemes, num_ccdf_lengths + 1);
    stats.n = zeros(num_schemes, num_lengths + 1);
    stats.s1 = zeros(num_schemes, num_lengths + 1);
    stats.s2 = zeros(num_schemes, num_lengths + 1);
    for c = 1:num_schemes
        switch schemes{c}
            case 'LO'
                model_power = calculate_EEPN_distortion_power_LO_phase_cancellation(Rx_phi, cfg);
            case 'CPR'
                model_power = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
            case 'TR'
                model_power = calculate_EEPN_distortion_power_full_compensation(Rx_phi, cfg);
            otherwise
                error('eepn:sim:unknownScheme', 'Unknown scheme "%s".', schemes{c});
        end
        model_power = cfg.system_noise_power + model_power(discard+1:end-discard);

        for j = 1:num_lengths+1
            if j == 1
                x = model_power;
            else
                B = block_lengths(j-1);
                num_blocks = floor(numel(model_power)/B);
                x = mean(reshape(model_power(1:num_blocks*B), B, num_blocks), 1).';
            end
            if j <= num_ccdf_lengths + 1
                stats.counts(:, c, j) = eepn.stats.count_exceedances(x, thresholds(:, c));
            end
            stats.n(c, j) = numel(x);
            stats.s1(c, j) = sum(x);
            stats.s2(c, j) = sum(x.^2);
        end
    end
end
