function stats = receiver_stage_power_statistics(cfg, seed, thresholds)
%RECEIVER_STAGE_POWER_STATISTICS One replication of the four receiver stages with paired model power.
%   stats = eepn.sim.receiver_stage_power_statistics(cfg, seed, thresholds) runs the signal chain
%   once (rng(seed)) and evaluates LO phase cancellation, CPR, timing recovery and full
%   compensation of order cfg.compensation_order on the same LO phase. Only exceedance counts
%   and sums are returned, so nothing proportional to the number of symbols outlives the call
%   (memory per parfor worker).
%
%   Third index "kind": 1 = simulated error power (moving average over
%   cfg.block_length_SNR_evaluation), 2 = model power (instantaneous), 3 = model power averaged
%   over the same block. thresholds is [grid x stage].
%   stats.counts  [grid x stage x kind] samples at or above each threshold
%   stats.n, stats.sum, stats.sumsq  [stage x kind] sample count, sum and sum of squares

    rng(seed);
    discard = cfg.discard_symbols_analysis;
    trim = @(x) x(discard+1:end-discard);
    block_length = cfg.block_length_SNR_evaluation;

    [Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);

    num_stages = 4;
    Rx_stage = cell(1, num_stages);
    model_power = cell(1, num_stages);
    Rx_stage{1} = LO_phase_cancellation(Rx_symbols, Rx_phi, cfg);
    Rx_stage{2} = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg);
    model_power{1} = calculate_EEPN_distortion_power_LO_phase_cancellation(Rx_phi, cfg);
    model_power{2} = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
    [Rx_stage{3}, model_power{3}] = timing_recovery(Rx_symbols, [], Tx_symbols, Rx_phi, cfg);
    [Rx_stage{4}, model_power{4}] = full_compensation(Rx_symbols, Tx_symbols, Rx_phi, cfg);
    clear Rx_symbols Rx_phi;

    num_kinds = 3;
    stats.counts = zeros(size(thresholds, 1), num_stages, num_kinds);
    stats.n = zeros(num_stages, num_kinds);
    stats.sum = zeros(num_stages, num_kinds);
    stats.sumsq = zeros(num_stages, num_kinds);
    for s = 1:num_stages
        samples = {estimate_moving_error_power(Rx_stage{s}, Tx_symbols, cfg), ...
                   cfg.system_noise_power + trim(model_power{s}(:)), ...
                   cfg.system_noise_power + trim(movmean(model_power{s}(:), block_length))};
        for kind = 1:num_kinds
            x = samples{kind};
            stats.counts(:, s, kind) = eepn.stats.count_exceedances(x, thresholds(:, s));
            stats.n(s, kind) = numel(x);
            stats.sum(s, kind) = sum(x);
            stats.sumsq(s, kind) = sum(x.^2);
        end
    end
end
