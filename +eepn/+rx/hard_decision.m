function decided_symbols = hard_decision(received_symbols, mod_order)
%HARD_DECISION Nearest square-QAM constellation point (unit average power) for each symbol.
%   decided_symbols = eepn.rx.hard_decision(received_symbols, mod_order)

    decided_symbols = qammod(qamdemod(received_symbols, mod_order, 'UnitAveragePower', true), ...
                             mod_order, 'UnitAveragePower', true);
end
