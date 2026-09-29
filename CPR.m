function [Rx_symbols_CPR, phase_est] = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg)
%CPR Carrier phase recovery, in one of three modes (cfg.CPR_mode).
%   Rx_symbols is the symbol-rate receive signal (after CD compensation,
%   matched filtering and downsampling). cfg.CPR_window_length sets the
%   averaging/block length of the data-aided and blind phase estimates.
%
%   cfg.CPR_mode selects the phase estimator:
%     'phase_based' - Ideal, genie-aided estimate: local mean of the true
%                     LO phase itself (Rx_phi, the oversampled, unwrapped
%                     LO phase vector; downsampled here by
%                     cfg.oversampling_factor), averaged over the same
%                     CD-memory window (cfg.CD_memory+1 symbols) as
%                     calculate_EEPN_distortion_power_CPR's a0 term, so
%                     this mode is the direct empirical counterpart of
%                     that model rather than a receiver-realistic design
%                     (cfg.CPR_window_length is not used here). Not
%                     realizable by an actual receiver. Requires Rx_phi,
%                     ignores Tx_symbols.
%     'data_aided'  - Fully data-aided ideal data remodulation (IDR):
%                     angle(movmean(conj(Tx_symbols).*Rx_symbols, ...)),
%                     averaged over cfg.CPR_window_length symbols.
%                     Requires Tx_symbols, ignores Rx_phi.
%     'blind'       - Blind phase search (BPS), see private/
%                     blind_phase_search.m for the reference. Ignores
%                     Rx_phi; needs cfg.mod_order and
%                     cfg.CPR_BPS_num_test_phases instead. Blind
%                     feedforward recovery for square QAM can only
%                     resolve the phase modulo pi/2 (the constellation's
%                     own rotational symmetry); if Tx_symbols is given
%                     (non-empty), it is used once, exactly as a training
%                     sequence or differential decoding would be in a
%                     real receiver, to resolve that residual pi/2
%                     ambiguity (see private/resolve_phase_ambiguity.m),
%                     not to track the phase itself. Pass [] for
%                     Tx_symbols to skip this and get the raw,
%                     ambiguity-affected estimate.
%
%   Pass [] for Tx_symbols or Rx_phi when the selected mode does not use
%   them (data_aided always needs Tx_symbols; blind only for ambiguity
%   resolution, see above).
%
%   Rx_symbols_CPR is a column vector of symbol-rate compensated symbols.
%   Optional phase_est returns the estimated phase offset per symbol.

    Rx_symbols = Rx_symbols(:);

    switch cfg.CPR_mode
        case 'phase_based'
            Rx_phi_symbols = Rx_phi(1:cfg.oversampling_factor:end);
            phase_est = movmean(Rx_phi_symbols(:), cfg.CD_memory+1);

        case 'data_aided'
            Tx_symbols = Tx_symbols(:);
            phase_est = angle(movmean(conj(Tx_symbols).*Rx_symbols, cfg.CPR_window_length));

        case 'blind'
            phase_est = blind_phase_search(Rx_symbols, cfg);
            if ~isempty(Tx_symbols)
                phase_est = resolve_phase_ambiguity(Rx_symbols, Tx_symbols, phase_est);
            end

        otherwise
            error('CPR:UnknownMode', 'Unknown cfg.CPR_mode "%s".', cfg.CPR_mode);
    end

    Rx_symbols_CPR = Rx_symbols .* exp(-1j*phase_est);
end
