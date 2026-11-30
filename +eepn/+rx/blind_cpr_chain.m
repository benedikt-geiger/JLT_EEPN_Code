function [compensated_symbols, phase_estimate] = blind_cpr_chain(received_symbols, transmitted_symbols, cfg)
%BLIND_CPR_CHAIN Blind CPR: blind phase search, then two decision-directed refinements.
%   [compensated_symbols, phase_estimate] = eepn.rx.blind_cpr_chain(received_symbols, transmitted_symbols, cfg)
%   transmitted_symbols are used only to resolve the phase ambiguity of the blind phase search.

    bps_cfg = cfg;
    bps_cfg.CPR_mode = 'blind';
    [~, phase_estimate] = CPR(received_symbols, transmitted_symbols, [], bps_cfg);

    % Decisions on the derotated symbols replace the known symbols of data-aided CPR.
    decision_directed_cfg = cfg;
    decision_directed_cfg.CPR_mode = 'data_aided';
    for refinement = 1:2
        decided_symbols = eepn.rx.hard_decision(received_symbols.*exp(-1j*phase_estimate), cfg.mod_order);
        [~, phase_estimate] = CPR(received_symbols, decided_symbols, [], decision_directed_cfg);
    end
    compensated_symbols = received_symbols(:).*exp(-1j*phase_estimate);
end
