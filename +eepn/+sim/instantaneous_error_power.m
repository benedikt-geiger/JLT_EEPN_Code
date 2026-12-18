function error_power = instantaneous_error_power(cfg, schemes, mode)
%INSTANTANEOUS_ERROR_POWER Instantaneous EEPN error power |e_l|^2 of several schemes on one chain realization.
%   error_power = eepn.sim.instantaneous_error_power(cfg, schemes, mode) runs the signal chain once
%   (generate_received_symbols, global random stream; cfg.Tx_symbols may preset the symbols) and
%   returns a cell with one column vector per scheme of |e_l|^2 = |y_l - x_l|^2 after
%   eepn.rx.compensate(..., schemes{s}, mode), without the cfg.discard_symbols_analysis symbols at
%   both ends. All schemes see the same LO phase and the same symbols. With cfg.linewidth_Tx > 0 the
%   transmitter phase noise is part of the chain (see eepn.rx.compensate).

    [chain.Rx, chain.Tx, chain.Rx_phi, chain.Rx_up, chain.Tx_phi] = generate_received_symbols(cfg);
    discard = cfg.discard_symbols_analysis;
    error_power = cell(1, numel(schemes));
    for s = 1:numel(schemes)
        eepn_error = eepn.rx.compensate(chain, cfg, schemes{s}, mode) - chain.Tx;   % e_l
        error_power{s} = abs(eepn_error(discard+1:end-discard)).^2;
    end
end
