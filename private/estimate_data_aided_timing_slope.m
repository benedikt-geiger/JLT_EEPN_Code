function a1 = estimate_data_aided_timing_slope(Rx_symbols_CPR0, Tx_symbols, half, cfg)
%ESTIMATE_DATA_AIDED_TIMING_SLOPE Block-wise data-aided linear FDPE slope.
%   Rx_symbols_CPR0 is the symbol-rate receive signal with the local
%   order-0 (constant) phase term already removed (e.g. by CPR with
%   cfg.CPR_mode = 'data_aided'). Tx_symbols is the aligned, known
%   transmit symbol sequence. half is the half-width, in symbols, of the
%   CD-memory window (see calculate_EEPN_distortion_power_timing_recovery).
%
%   Each cfg.timing_recovery_xcorr_block_length-symbol block (with
%   cfg.compensation_block_overlap overlap ratio) is cross-correlated
%   against the corresponding Tx_symbols block over
%   +/-cfg.timing_recovery_akf_length lags. A line is then fit to the
%   phase of that correlation function's DFT; its slope is a
%   feedforward, data-aided estimate of the local linear FDPE slope,
%   following the data-aided timing estimate in KnowledgeDataBase/
%   EEPN_distortion_distribution_power/TGN_Timing_Investigation.m and
%   Many_Iterations_Clean_TGN_Comparion_Mitigation.m. Since that slope is
%   estimated on the short +/-cfg.timing_recovery_akf_length lag grid, it
%   is rescaled to the raw window-offset units used elsewhere in this
%   codebase (the same units as calculate_EEPN_distortion_power_
%   timing_recovery's phase_fit.slope).
%
%   cfg.timing_recovery_xcorr_block_length is DELIBERATELY separate from
%   cfg.compensation_block_length (which apply_block_fdpe_filter uses
%   below to decide how often the resulting a1 gets a fresh FIR-filter
%   realization, shared across every mode in timing_recovery.m and
%   full_compensation.m). Sweeping this estimator's OWN block length
%   in isolation (reference parameters in experiments/
%   compare_timing_recovery_modes.m) found a minimum error power around
%   400-600 symbols (mean/tail simulated error power both ~1.6% above
%   the model there, vs. ~4.7% at the old shared default of 1000) --
%   shorter blocks give the piecewise-constant a1 assumption less time to
%   go stale relative to the true, continuously drifting a1, while still
%   leaving enough data per cross-correlation for an acceptable SNR;
%   confirmed via a1-vs-a0 decomposition that this gap is caused entirely
%   by a1 estimation noise (uncorrelated with a0, which is already exact
%   to 4 significant figures at every percentile tested up to 99.99%) --
%   not, as might be suspected, a residual order-0 phase error. Changing
%   cfg.compensation_block_length itself was also tried and works about
%   as well (verified to not measurably affect 'phase_based'/'blind'
%   error power either, since they only use it for the FIR update rate),
%   but decoupling the two avoids re-tuning apply_block_fdpe_filter's
%   update rate for every mode just to fix this estimator's own
%   bias-variance tradeoff, and leaves room for the two to diverge
%   further under different reference parameters.
%
%   a1 is a column vector the same length as Rx_symbols_CPR0, piecewise
%   constant over each block (only the value at each block's center is
%   actually used by apply_block_fdpe_filter, but broadcasting it across
%   the block makes a1 directly plottable against symbol index).

    Rx_symbols_CPR0 = Rx_symbols_CPR0(:);
    Tx_symbols = Tx_symbols(:);
    N = length(Rx_symbols_CPR0);

    AKF_length = cfg.timing_recovery_akf_length;
    block_length = cfg.timing_recovery_xcorr_block_length;
    overlap = round(cfg.compensation_block_overlap*block_length);
    hop = block_length - overlap;

    starts = 1:hop:(N - block_length + 1);
    x_data = (-AKF_length:AKF_length).';

    a1 = zeros(N, 1);
    for iter = 1:numel(starts)
        start_idx = starts(iter);
        end_idx = start_idx + block_length - 1;

        r = xcorr(Rx_symbols_CPR0(start_idx:end_idx), Tx_symbols(start_idx:end_idx), AKF_length);
        angle_func = fftshift(angle(fft(ifftshift(r))));

        p1 = polyfit(x_data, angle_func, 1);
        slope_AKF = p1(1);

        % Convert from the short AKF-lag grid to the raw window-offset
        % units used by apply_block_fdpe_filter and phase_fit.slope
        % elsewhere in this codebase. The sign is negated: xcorr(Rx, Tx)
        % measures the phase trend of Rx relative to Tx as a function of
        % lag, which is the negative of the FDPE slope a1 (the phase
        % trend of the received signal itself); empirically verified
        % against calculate_EEPN_distortion_power_timing_recovery's a1
        % (correlation -0.98 without this sign flip, +0.98 with it).
        a1(start_idx:end_idx) = -slope_AKF*AKF_length/half;
    end
end
