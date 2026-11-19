function a1 = estimate_blind_timing_slope_symbolsync(Rx_symbols, Rx_symbols_up, Tx_symbols, cfg)
%ESTIMATE_BLIND_TIMING_SLOPE_SYMBOLSYNC Blind linear FDPE slope via a
%decision-directed symbol timing synchronizer, with no true Tx_symbols
%used for tracking.
%   Rx_symbols is the symbol-rate receive signal; Rx_symbols_up is the
%   same signal before downsampling (cfg.oversampling_factor
%   samples/symbol). Tx_symbols is the aligned, known transmit sequence,
%   used ONLY (via CPR's 'blind' mode) to resolve blind_phase_search.m's
%   inherent pi/2 QAM rotational ambiguity once -- exactly as CPR.m's own
%   'blind' mode and full_compensation.m's 'blind' mode already do; see
%   private/resolve_phase_ambiguity.m. It is never used to track a0 or
%   a1, unlike estimate_data_aided_timing_slope_symbolsync.m (which this
%   file replaces for cfg.timing_recovery_mode = 'blind').
%
%   Pipeline: CPR (cfg.CPR_mode forced to 'blind', i.e. blind_phase_
%   search.m) estimates the local order-0 phase at the symbol rate; that
%   estimate is nearest-neighbor upsampled and used to derotate
%   Rx_symbols_up. The result is fed to a comm.SymbolSynchronizer with a
%   'Zero-Crossing (decision-directed)' timing error detector -- the same
%   TED validated for cfg.timing_recovery_data_aided_algorithm =
%   'symbol_synchronizer' (correlation 0.99 with the true a1 there, see
%   the now-removed estimate_data_aided_timing_slope_symbolsync.m).
%   "Decision-directed" only means the TED acts on hard decisions of the
%   RECEIVED symbols (nearest constellation point); it does not require
%   knowledge of the true Tx_symbols, so it is compatible with a blind
%   receiver structure as long as the order-0 precorrection feeding it is
%   also blind, which is the only change from the data-aided version
%   above. This is expected to track the a0/a1 decomposition symmetry
%   already documented in timing_recovery.m for the data-aided case (a0
%   contributes negligibly once precorrected; nearly the entire gap comes
%   from a1 estimation noise) -- but here validate against the true a1
%   from calculate_EEPN_distortion_power_timing_recovery before relying
%   on it, since the earlier attempt at a comm.SymbolSynchronizer-based
%   blind a1 estimator (non-data-aided TEDs Gardner/Early-Late with a raw
%   blind_phase_search.m precorrection instead of CPR) failed (correlation
%   ~-0.04/0.10); this file differs from that attempt in BOTH particulars
%   (decision-directed TED, CPR-based precorrection), so it must be
%   re-validated rather than assumed to work.
%
%   cfg.timing_recovery_blind_symbolsync_loop_bandwidth and cfg.
%   timing_recovery_blind_symbolsync_damping_factor configure the
%   synchronizer, kept separate from cfg.timing_recovery_symbolsync_
%   loop_bandwidth/_damping_factor (the data-aided values) since the
%   blind order-0 precorrection is noisier and may have a different
%   optimum; recalibrate by sweeping against the true a1 if changed.
%
%   The unwrapped, symbol-rate timing-error trajectory tau is converted
%   to a1 via a1 = cfg.timing_recovery_blind_symbolsync_scale *
%   (tau - round(mean(tau))). Unlike the deleted data-aided version's
%   fixed reference point ("tau - 1"), the reference here is determined
%   PER CALL as round(mean(tau)), not hardcoded -- empirically, the
%   synchronizer's steady-state tau settles near a DIFFERENT integer
%   depending on the noise realization (observed both -1 and +1 across
%   two rng seeds at otherwise identical parameters, i.e. a genuine
%   run-to-run modulo-1-symbol lock ambiguity of the decision-directed
%   loop under the noisier blind precorrection, not a fixed calibration
%   constant like the data-aided version had). round(mean(tau)) resolves
%   this per run using only the synchronizer's own output (no Tx_symbols
%   involved, so this stays genuinely blind) and was verified to
%   correctly recover both observed lock points. cfg.timing_recovery_
%   blind_symbolsync_scale itself (the slope factor, not the reference
%   point) is unaffected by this ambiguity and stays close to the
%   data-aided value (0.54*2*pi/cfg.CD_memory, within ~3%); recalibrate
%   it the same way as before (fit tau against the true a1 on a genie
%   run) if the loop parameters, TED or the symbol-rate/CD-memory regime
%   change.
%
%   a1 is a column vector the same length as Rx_symbols.

    cfg_CPR = cfg;
    cfg_CPR.CPR_mode = 'blind';
    [~, a0] = CPR(Rx_symbols, Tx_symbols, [], cfg_CPR);

    a0_up = repelem(a0(:), cfg.oversampling_factor);
    N_up = min(length(Rx_symbols_up), length(a0_up));
    Rx_symbols_up_order0_compensated = Rx_symbols_up(1:N_up) .* exp(-1j*a0_up(1:N_up));

    ted = 'Zero-Crossing (decision-directed)';
    if isfield(cfg, 'timing_recovery_blind_symbolsync_ted')
        ted = cfg.timing_recovery_blind_symbolsync_ted;   % e.g. 'Mueller-Muller (decision-directed)'
    end
    synchronizer = comm.SymbolSynchronizer( ...
        'SamplesPerSymbol', cfg.oversampling_factor, ...
        'TimingErrorDetector', ted, ...
        'NormalizedLoopBandwidth', cfg.timing_recovery_blind_symbolsync_loop_bandwidth, ...
        'DampingFactor', cfg.timing_recovery_blind_symbolsync_damping_factor);
    [~, timing_error] = synchronizer(Rx_symbols_up_order0_compensated);

    tau = unwrap(timing_error*2*pi)/(2*pi);
    tau = tau(1:cfg.oversampling_factor:end);
    tau_ref = round(mean(tau));

    N = length(Rx_symbols);
    a1 = zeros(N, 1);
    n_valid = min(N, length(tau));
    a1(1:n_valid) = cfg.timing_recovery_blind_symbolsync_scale*(tau(1:n_valid) - tau_ref);
end
