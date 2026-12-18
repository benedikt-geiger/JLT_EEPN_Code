function stats = distortion_power_statistics(cfg, schemes, modes, seed, thresholds)
%DISTORTION_POWER_STATISTICS One replication: EEPN distortion power of each scheme, modeled and simulated.
%   stats = eepn.sim.distortion_power_statistics(cfg, schemes, modes, seed, thresholds) runs the
%   signal chain once (rng(seed)) and evaluates every scheme on the same LO phase:
%   schemes     names of eepn.theory.compensation_order, e.g. {'LOPC', 'CPR', 'TR', 'AF8'}
%   modes       receiver realizations of eepn.rx.compensate, e.g. {'genie'} or {'genie', 'blind'}
%   thresholds  [threshold x scheme] grid of the exceedance counts
%
%   Kinds (third index), all in the role of the EEPN distortion power sigma2_EEPN,l:
%     1             model: EEPN distortion power of the TGN model (eepn.theory.model_distortion_power)
%     2             model_block: its moving average over cfg.block_length_SNR_evaluation symbols
%     2 + m         simulation in modes{m}: moving variance of the EEPN-induced error e_l = y_l - x_l
%                   over the same block (estimate_moving_error_power); averaging the instantaneous
%                   EEPN error power over the block removes the data-induced fluctuation
%   With cfg.linewidth_Tx > 0 the transmitter phase noise is part of the chain (eepn.rx.compensate).
%   Model kinds include cfg.system_noise_power. LO-PC exists only genie-aided; its other simulation
%   kinds stay NaN. Only counts and sums are returned, so nothing proportional to the number of
%   symbols outlives the call (memory per parfor worker).
%   stats.counts  [threshold x scheme x kind] samples at or above each threshold
%   stats.n, stats.sum, stats.sumsq  [scheme x kind] sample count, sum and sum of squares

    rng(seed);
    discard = cfg.discard_symbols_analysis;
    trim = @(x) x(discard+1:end-discard);
    block_length = cfg.block_length_SNR_evaluation;

    [chain.Rx, chain.Tx, chain.Rx_phi, chain.Rx_up, chain.Tx_phi] = generate_received_symbols(cfg);

    num_schemes = numel(schemes);
    num_kinds = 2 + numel(modes);
    stats.counts = nan(size(thresholds, 1), num_schemes, num_kinds);
    stats.n = nan(num_schemes, num_kinds);
    stats.sum = nan(num_schemes, num_kinds);
    stats.sumsq = nan(num_schemes, num_kinds);

    for s = 1:num_schemes
        model = eepn.theory.model_distortion_power(chain.Rx_phi, cfg, schemes{s});
        samples = cell(1, num_kinds);
        samples{1} = cfg.system_noise_power + trim(model);
        samples{2} = cfg.system_noise_power + trim(movmean(model, block_length));
        for m = 1:numel(modes)
            if strcmp(schemes{s}, 'LOPC') && ~strcmp(modes{m}, 'genie')
                continue
            end
            compensated = eepn.rx.compensate(chain, cfg, schemes{s}, modes{m});
            samples{2 + m} = estimate_moving_error_power(compensated, chain.Tx, cfg);
        end

        for kind = 1:num_kinds
            x = samples{kind};
            if isempty(x)
                continue
            end
            stats.counts(:, s, kind) = eepn.stats.count_exceedances(x, thresholds(:, s));
            stats.n(s, kind) = numel(x);
            stats.sum(s, kind) = sum(x);
            stats.sumsq(s, kind) = sum(x.^2);
        end
    end
end
