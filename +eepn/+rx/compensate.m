function compensated_symbols = compensate(chain, cfg, scheme, mode)
%COMPENSATE Received symbols after one compensation scheme, realized in one receiver mode.
%   compensated_symbols = eepn.rx.compensate(chain, cfg, scheme, mode)
%   chain   struct with the outputs of generate_received_symbols: Rx (symbols after CDC and
%           matched filter), Tx (transmitted symbols), Rx_phi (oversampled LO phase), Rx_up
%           (oversampled received signal, needed by blind timing recovery)
%   scheme  'LOPC', 'CPR', 'TR' or 'AF<P>' (eepn.theory.compensation_order); 'AF1' realizes order 1
%           with full_compensation.m instead of timing_recovery.m
%   mode    'genie'       compensation from the known LO phase (code mode 'phase_based')
%           'data_aided'  estimation with the transmitted symbols
%           'blind'       estimation without the transmitted symbols; they only resolve the
%                         phase ambiguity (eepn.rx.blind_cpr_chain, blind_higher_order_chain)
%   LO phase cancellation exists only genie-aided. The receiver settings of the data-aided and
%   blind estimators (e.g. cfg.CPR_window_length, the timing recovery algorithm) come from cfg.
%   Optional field chain.Tx_phi (oversampled transmitter phase varphi_Tx,t, 5th output of
%   generate_received_symbols): it reaches the symbols as a common phase without EEPN, so the
%   genie-aided receiver also knows it and removes it; the data-aided and blind estimators track
%   it like the mean LO phase.

    P = eepn.theory.compensation_order(scheme);
    code_mode = eepn.rx.receiver_code_mode(mode);

    if strcmp(mode, 'genie') && isfield(chain, 'Tx_phi') && any(chain.Tx_phi)
        chain.Rx = chain.Rx(:) .* exp(-1j*chain.Tx_phi(1:cfg.oversampling_factor:end));
        chain.Rx_up = chain.Rx_up(:) .* exp(-1j*chain.Tx_phi(:));
    end

    if isnan(P)
        if ~strcmp(mode, 'genie')
            error('eepn:rx:loPhaseCancellationGenieOnly', ...
                'LO phase cancellation exists only genie-aided (got mode "%s").', mode);
        end
        compensated_symbols = LO_phase_cancellation(chain.Rx, chain.Rx_phi, cfg);
        return
    end

    if P == 0
        if strcmp(mode, 'blind')
            compensated_symbols = eepn.rx.blind_cpr_chain(chain.Rx, chain.Tx, cfg);
            return
        end
        cfg.CPR_mode = code_mode;
        compensated_symbols = CPR(chain.Rx, chain.Tx, chain.Rx_phi, cfg);
        return
    end

    % With cfg.full_compensation_realization = 'components' (realization_receiver_config, paper Sec. VII),
    % every order P >= 1 uses the same realization (full_compensation.m), so 'TR' and 'AF1' coincide.
    % Otherwise 'TR' is the timing recovery (timing_recovery.m) and 'AF1' the order 1 by full_compensation.m.
    components_realization = isfield(cfg, 'full_compensation_realization') && ...
        strcmp(cfg.full_compensation_realization, 'components');
    if strcmp(scheme, 'TR') && ~components_realization
        cfg.timing_recovery_mode = code_mode;
        compensated_symbols = timing_recovery(chain.Rx, chain.Rx_up, chain.Tx, chain.Rx_phi, cfg);
        return
    end

    cfg.compensation_order = P;
    if strcmp(mode, 'blind')
        compensated_symbols = eepn.rx.blind_higher_order_chain(chain.Rx, chain.Tx, cfg);
        return
    end
    cfg.full_compensation_mode = code_mode;
    compensated_symbols = full_compensation(chain.Rx, chain.Tx, chain.Rx_phi, cfg);
end
