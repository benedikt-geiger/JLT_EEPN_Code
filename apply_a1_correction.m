function Rx_symbols_out = apply_a1_correction(Rx_symbols, a0, a1, half, cfg)
%APPLY_A1_CORRECTION Derotate by a0 and apply an order-1 (linear-phase,
%i.e. timing) FDPE correction a1, via the same FIR block-filter
%realization timing_recovery.m uses internally (apply_block_fdpe_filter).
%   Rx_symbols is the symbol-rate receive signal (after CD compensation,
%   matched filtering and downsampling). a0 and a1 are per-symbol
%   coefficient vectors (see timing_recovery.m's phase_fit output); half
%   is the half-width, in symbols, of the CD-memory window they were
%   fitted over.
%
%   Exposed as a public entry point (Code/private/* is not visible from
%   Code/experiments/*.m) so an experiment script can apply an externally
%   modified a1 trajectory -- e.g. bandwidth-limited to emulate a
%   timing-recovery loop of finite tracking bandwidth -- without
%   reimplementing apply_block_fdpe_filter's FIR overlap-add realization.
%   See experiments/compare_timing_recovery_bandwidth.m.

    Rx_symbols_derotated = Rx_symbols(:) .* exp(-1j*a0(:));
    Rx_symbols_out = apply_block_fdpe_filter(Rx_symbols_derotated, a1(:).', half, cfg);
end
