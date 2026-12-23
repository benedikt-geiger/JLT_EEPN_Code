function mean_error_power = realization_mean_error_power(seed, cfg, schemes, modes)
%REALIZATION_MEAN_ERROR_POWER Mean instantaneous EEPN error power of one chain realization per scheme and mode.
%   mean_error_power = eepn.sim.realization_mean_error_power(seed, cfg, schemes, modes)
%   seed     seed of the chain realization (rng(seed, 'twister') before generate_received_symbols)
%   cfg      system and receiver configuration (with or without AWGN, cfg.block_length_SNR_evaluation = 1,
%            cfg.discard_symbols_analysis symbols removed at both ends by estimate_moving_error_power)
%   schemes  e.g. {'AF1', 'AF2', 'AF4', 'AF8'} (eepn.theory.compensation_order)
%   modes    e.g. {'genie', 'data_aided', 'blind'} (eepn.rx.compensate)
%   mean_error_power(s, m)  mean of |e_l|^2 (with AWGN if cfg has it) over the evaluated symbols;
%                           all schemes and modes compensate the same received symbols.
%   Paper Sec. VII-C (fig:mitigation:window, fig:mitigation:order).

    rng(seed, 'twister');
    [chain.Rx, chain.Tx, chain.Rx_phi, chain.Rx_up] = generate_received_symbols(cfg);
    mean_error_power = zeros(numel(schemes), numel(modes));
    for s = 1:numel(schemes)
        for m = 1:numel(modes)
            compensated = eepn.rx.compensate(chain, cfg, schemes{s}, modes{m});
            mean_error_power(s, m) = mean(estimate_moving_error_power(compensated(:), chain.Tx(:), cfg));
        end
    end
end
