function Rx_symbols_full = apply_data_aided_full_compensation_filter(Rx_symbols_CPR0, Tx_symbols, order, cfg)
%APPLY_DATA_AIDED_FULL_COMPENSATION_FILTER Block-wise data-aided order-m
%FDPE compensation via a cross-correlation/FFT phase-curve fit, applied
%directly on its own native lag grid.
%   Rx_symbols_CPR0 is the symbol-rate receive signal with the local
%   order-0 (constant) phase term already removed (e.g. by CPR with
%   cfg.CPR_mode = 'data_aided'). Tx_symbols is the aligned, known
%   transmit symbol sequence. order is the polynomial order m.
%
%   This is the order-m generalization of estimate_data_aided_timing_
%   slope.m / timing_recovery.m's 'xcorr_fft' (order 1): each
%   cfg.compensation_block_length-symbol block is cross-correlated
%   against the corresponding Tx_symbols block over
%   +/-cfg.full_compensation_akf_length lags, and a degree-order
%   polynomial is fit to the phase of that correlation function's DFT.
%
%   Unlike every other estimator in this codebase, the resulting
%   compensation filter is built and applied DIRECTLY on this same
%   +/-cfg.full_compensation_akf_length lag grid -- it does NOT go
%   through apply_block_fdpe_filter's coefficients/half/taps convention,
%   which rescales a fit to represent the full CD-memory window
%   (+/-half, thousands of symbols) using a short cfg.compensation_
%   filter_taps-tap filter. Applying that same rescaling here (as an
%   earlier version of this file did) means evaluating a polynomial FIT
%   ONLY VALID within +/-cfg.full_compensation_akf_length lags out to
%   +/-half instead: an extrapolation by a factor of half/AKF_length
%   (often >100x), which raises any noise in a coefficient of order p by
%   (half/AKF_length)^p. This is harmless for p=1 (where it was
%   originally validated) but catastrophic for p>=2: the simulated error
%   power got WORSE as cfg.compensation_order grew (the opposite of what
%   a correctly nested, correctly parametrized estimator must do), unlike
%   the true a1..am (which necessarily forms a decreasing sequence, and
%   unlike 'blind', which doesn't do this rescaling and already decreased
%   correctly with order). Building and applying the
%   filter directly on its own fitted lag grid (matching the reference
%   approach in KnowledgeDataBase/MasterThesis/EEPN_for_OFC.m, e.g. its
%   "CD hoeherer Ordnung + Timing + Phase" section) fixes this: simulated
%   error power now decreases monotonically with order, e.g. (at
%   cfg.full_compensation_akf_length = 50, the reference parameters in
%   experiments/compare_full_compensation_modes.m) 3.06e-3 at order 1
%   down to 9.10e-4 at order 10, each within about 1.1x-1.6x of the model
%   (calculate_EEPN_distortion_power_full_compensation), instead of the
%   previous 1.5x growing to 6.8x.
%
%   The polynomial fit itself is still done on the normalized lag grid
%   x = lag/cfg.full_compensation_akf_length in [-1,1] (not the raw
%   integer lags) to avoid the same badly-conditioned-Vandermonde problem
%   already hit (and fixed the same way) elsewhere in this codebase; the
%   fitted coefficients are converted back to the raw lag domain before
%   evaluating the compensation filter, so the fit and evaluation grids
%   still match exactly (no extrapolation).
%
%   Rx_symbols_full is a column vector of symbol-rate compensated
%   symbols; samples before the first block, in its guard region, or
%   past the last full block are left at zero, matching apply_block_
%   fdpe_filter's convention (they fall inside the region that
%   cfg.discard_symbols_analysis removes from every analysis here).

    Rx_symbols_CPR0 = Rx_symbols_CPR0(:);
    Tx_symbols = Tx_symbols(:);
    N = length(Rx_symbols_CPR0);

    AKF_length = cfg.full_compensation_akf_length;
    block_length = cfg.compensation_block_length;
    overlap = round(cfg.compensation_block_overlap*block_length);
    hop = block_length - overlap;
    guard = floor(overlap/2);

    starts = 1:hop:(N - block_length + 1);
    lags = (-AKF_length:AKF_length).';
    x_norm = lags/AKF_length;
    powers = (0:order).';

    Rx_symbols_full = zeros(N, 1);
    for iter = 1:numel(starts)
        start_idx = starts(iter);
        end_idx = start_idx + block_length - 1;

        write_start = start_idx + guard;
        write_end = write_start + hop - 1;
        if write_end > N
            continue
        end

        r = xcorr(Rx_symbols_CPR0(start_idx:end_idx), Tx_symbols(start_idx:end_idx), AKF_length);
        angle_func = fftshift(angle(fft(ifftshift(r))));

        c_norm_desc = polyfit(x_norm, angle_func, order);   % descending powers, on the normalized grid
        c_norm_asc = fliplr(c_norm_desc);                    % ascending: c_norm_asc(p+1) = coeff of x_norm^p
        c_raw_asc = c_norm_asc(:)./(AKF_length.^powers);     % same coefficients, in raw-lag units
        c_raw_desc = fliplr(c_raw_asc.');

        phase_ramp = polyval(c_raw_desc, lags);   % evaluate on the SAME raw lag grid used for the fit
        % ifftshift (not fftshift) before ifft: for the odd length 2*AKF_length+1, fftshift would shift
        % the frequency response by one bin (fixed 2026-11-23; cost about 0.1 dB already at order 1).
        comp_filter = fftshift(ifft(ifftshift(exp(-1j*phase_ramp))));

        block_out = conv(Rx_symbols_CPR0(start_idx:end_idx), comp_filter, 'same');
        Rx_symbols_full(write_start:write_end) = block_out((guard+1):(guard+hop));
    end
end
