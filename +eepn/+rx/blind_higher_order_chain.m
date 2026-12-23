function compensated_symbols = blind_higher_order_chain(received_symbols, transmitted_symbols, cfg)
%BLIND_HIGHER_ORDER_CHAIN Blind compensation of order cfg.compensation_order.
%   compensated_symbols = eepn.rx.blind_higher_order_chain(received_symbols, transmitted_symbols, cfg)
%   The blind CPR chain provides first decisions; the components of order 1..P are estimated with
%   these decisions in place of the transmitted symbols, and cfg.full_compensation_blind_feedback_rounds
%   times new decisions are taken from the compensated symbols and the estimate is repeated.
%   transmitted_symbols are used only to resolve the phase ambiguity.
%   With cfg.full_compensation_realization = 'components' (paper Sec. VII-B), the chain is the 'blind'
%   mode of full_compensation.m. Otherwise the former realization runs: data-aided full
%   compensation ('xcorr_fft') with the decisions, default one feedback round.

    if isfield(cfg, 'full_compensation_realization') && strcmp(cfg.full_compensation_realization, 'components')
        cfg.full_compensation_mode = 'blind';
        compensated_symbols = full_compensation(received_symbols, transmitted_symbols, [], cfg);
        return
    end

    feedback_rounds = 1;
    if isfield(cfg, 'full_compensation_blind_feedback_rounds')
        feedback_rounds = cfg.full_compensation_blind_feedback_rounds;
    end

    cpr_output = eepn.rx.blind_cpr_chain(received_symbols, transmitted_symbols, cfg);
    decided_symbols = eepn.rx.hard_decision(cpr_output, cfg.mod_order);

    decision_directed_cfg = cfg;
    decision_directed_cfg.full_compensation_mode = 'data_aided';
    decision_directed_cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';
    for estimate = 1:1+feedback_rounds
        compensated_symbols = full_compensation(received_symbols, decided_symbols, [], decision_directed_cfg);
        decided_symbols = eepn.rx.hard_decision(compensated_symbols(:), cfg.mod_order);
    end
end
