function realization = realization_block_error_power(seed, cfg, schemes, modes, B)
%REALIZATION_BLOCK_ERROR_POWER Block-averaged EEPN error power of one chain realization for every scheme and mode.
%   realization = eepn.sim.realization_block_error_power(seed, cfg, schemes, modes, B)
%   seed     seed of the chain realization (rng(seed, 'threefry') before generate_received_symbols)
%   cfg      system and receiver configuration (with AWGN, cfg.block_length_SNR_evaluation = 1)
%   schemes  e.g. {'CPR', 'TR', 'AF8'} (eepn.theory.compensation_order); modes e.g. {'genie', 'blind'}
%   B        block length in symbols
%   All schemes and modes compensate the same received symbols (eepn.rx.compensate). The first mode is the
%   reference of the paired excess (normally 'genie').
%   realization.block_power{s, m}        block-averaged EEPN error power |e_l|^2 (with AWGN), one value per block
%   realization.sum_error_power(s, m)    sum of the instantaneous EEPN error power over the evaluated symbols
%   realization.sum_paired_excess(s, m)  same sum minus that of the first mode
%   realization.num_samples(s, m)        number of evaluated symbols
%   Paper Sec. IX (fig:realization:block_snr).

    rng(seed, 'threefry');      % default generator of the parfor workers; the client gives the same realization
    [chain.Rx, chain.Tx, chain.Rx_phi, chain.Rx_up] = generate_received_symbols(cfg);
    num_schemes = numel(schemes);
    num_modes = numel(modes);
    realization.block_power = cell(num_schemes, num_modes);
    realization.sum_error_power = zeros(num_schemes, num_modes);
    realization.sum_paired_excess = zeros(num_schemes, num_modes);
    realization.num_samples = zeros(num_schemes, num_modes);
    for s = 1:num_schemes
        for m = 1:num_modes
            compensated = eepn.rx.compensate(chain, cfg, schemes{s}, modes{m});
            error_power = estimate_moving_error_power(compensated(:), chain.Tx(:), cfg);
            if m == 1, reference_error_power = error_power; end
            realization.block_power{s, m} = eepn.stats.block_average(error_power, B);
            realization.sum_error_power(s, m) = sum(error_power);
            realization.sum_paired_excess(s, m) = sum(error_power - reference_error_power);
            realization.num_samples(s, m) = numel(error_power);
        end
    end
end
