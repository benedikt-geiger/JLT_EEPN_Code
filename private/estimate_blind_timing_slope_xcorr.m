function a1 = estimate_blind_timing_slope_xcorr(Rx_symbols_CPR0, half, cfg)
%ESTIMATE_BLIND_TIMING_SLOPE_XCORR Blind (decision-directed) block-wise
%FDPE slope, no true Tx_symbols used for tracking.
%   Rx_symbols_CPR0 is the symbol-rate receive signal with the local
%   order-0 (constant) phase term already removed (e.g. by CPR with
%   cfg.CPR_mode = 'blind'). half is the half-width, in symbols, of the
%   CD-memory window (see calculate_EEPN_distortion_power_timing_recovery).
%
%   Mirrors estimate_data_aided_timing_slope.m's block/AKF-lag
%   cross-correlation + FFT phase-slope-fit exactly (same feedforward,
%   block-averaged architecture, unlike a continuously-running PLL/
%   comm.SymbolSynchronizer -- see estimate_blind_timing_slope_symbolsync.m),
%   but cross-correlates against per-symbol HARD DECISIONS (nearest
%   16-QAM constellation point on Rx_symbols_CPR0) instead of the true
%   Tx_symbols, so this stays genuinely blind, never using Tx_symbols to
%   track a1 (only CPR's 'blind' mode uses Tx_symbols once, to resolve
%   blind_phase_search.m's inherent pi/2 ambiguity -- see timing_recovery.m).
%
%   Uses its own cfg.timing_recovery_blind_xcorr_akf_length/_block_length,
%   deliberately kept separate from cfg.timing_recovery_akf_length/
%   cfg.timing_recovery_xcorr_block_length (the data_aided values), for
%   the same reason cfg.timing_recovery_xcorr_block_length is kept
%   separate from cfg.compensation_block_length: the (here, blind)
%   precorrection feeding this estimator may have a different
%   bias-variance optimum -- see estimate_data_aided_timing_slope.m.
%
%   This estimator was found to be far more sensitive to CPR's BPS
%   angular quantization (cfg.CPR_BPS_num_test_phases) than
%   estimate_blind_timing_slope_symbolsync.m's PLL-based estimate is: at
%   BPS's coarse default of 32 trial angles, the resulting a0 has a
%   smooth, highly autocorrelated bias (not just added noise) that this
%   estimator cannot distinguish from the true a1 signal -- even though
%   that same bias barely shows up in CPR's own (variance-only) error-
%   power comparison between 'blind' and 'data_aided'. Raising
%   cfg.CPR_BPS_num_test_phases for this precorrection only (via
%   cfg.timing_recovery_blind_bps_num_test_phases in timing_recovery.m,
%   not the global default) to 128-512 closes nearly all of the resulting
%   gap: at the reference parameters (experiments/compare_timing_recovery_
%   modes.m), B=512 with akf_length=15/block_length=450 matched
%   xcorr_fft's error power almost exactly (~1.7% above model, vs. ~9-15%
%   for every 'symbolsync' variant tried); B=128 (the timing_recovery.m
%   default, a compute/accuracy tradeoff) reaches ~2.4%. A second BPS pass
%   run on the timing-corrected signal was tried and did not help (the
%   bias is structural, not reduced by cleaner input).
%
%   a1 is a column vector the same length as Rx_symbols_CPR0, piecewise
%   constant over each block (only the value at each block's center is
%   actually used by apply_block_fdpe_filter, but broadcasting it across
%   the block makes a1 directly plottable against symbol index, matching
%   estimate_data_aided_timing_slope.m's convention).

    Rx_symbols_CPR0 = Rx_symbols_CPR0(:);
    N = length(Rx_symbols_CPR0);

    constellation = qammod((0:cfg.mod_order-1).', cfg.mod_order, 'UnitAveragePower', true);
    dist_sq = abs(Rx_symbols_CPR0 - constellation.').^2;
    [~, idx_min] = min(dist_sq, [], 2);
    decisions = constellation(idx_min);

    AKF_length = cfg.timing_recovery_blind_xcorr_akf_length;
    block_length = cfg.timing_recovery_blind_xcorr_block_length;
    overlap = round(cfg.compensation_block_overlap*block_length);
    hop = block_length - overlap;

    starts = 1:hop:(N - block_length + 1);
    x_data = (-AKF_length:AKF_length).';

    a1 = zeros(N, 1);
    for iter = 1:numel(starts)
        start_idx = starts(iter);
        end_idx = start_idx + block_length - 1;

        r = xcorr(Rx_symbols_CPR0(start_idx:end_idx), decisions(start_idx:end_idx), AKF_length);
        angle_func = fftshift(angle(fft(ifftshift(r))));

        p1 = polyfit(x_data, angle_func, 1);
        slope_AKF = p1(1);

        % Same sign/scale convention as estimate_data_aided_timing_slope.m
        % (empirically verified there against the true a1: correlation
        % -0.98 without the sign flip, +0.98 with it).
        a1(start_idx:end_idx) = -slope_AKF*AKF_length/half;
    end
end
