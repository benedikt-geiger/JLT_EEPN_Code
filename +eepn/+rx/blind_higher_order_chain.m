function compensated_symbols = blind_higher_order_chain(received_symbols, transmitted_symbols, cfg)
%BLIND_HIGHER_ORDER_CHAIN Blind compensation of order cfg.compensation_order.
%   compensated_symbols = eepn.rx.blind_higher_order_chain(received_symbols, transmitted_symbols, cfg)
%   The blind CPR chain provides first decisions; then, twice, the data-aided full compensation
%   runs with these decisions in place of the transmitted symbols and new decisions are taken
%   from its output. transmitted_symbols are used only to resolve the phase ambiguity.

    cpr_output = eepn.rx.blind_cpr_chain(received_symbols, transmitted_symbols, cfg);
    decided_symbols = eepn.rx.hard_decision(cpr_output, cfg.mod_order);

    decision_directed_cfg = cfg;
    decision_directed_cfg.full_compensation_mode = 'data_aided';
    decision_directed_cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';
    for refinement = 1:2
        compensated_symbols = full_compensation(received_symbols, decided_symbols, [], decision_directed_cfg);
        decided_symbols = eepn.rx.hard_decision(compensated_symbols(:), cfg.mod_order);
    end
end
