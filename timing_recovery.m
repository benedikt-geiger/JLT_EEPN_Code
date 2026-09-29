function [Rx_symbols_TR, EEPN_power, phase_fit] = timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg)
%TIMING_RECOVERY Reverse the local order-1 (linear) FDPE, in one of
%several modes (cfg.timing_recovery_mode).
%   Rx_symbols is the symbol-rate receive signal (after CD compensation,
%   matched filtering and downsampling); Rx_symbols_up is the same signal
%   before downsampling (cfg.oversampling_factor samples/symbol), needed
%   only by cfg.timing_recovery_mode = 'blind' (its comm.SymbolSynchronizer-
%   based a1 estimator).
%   cfg.compensation_filter_taps, cfg.compensation_block_length and
%   cfg.compensation_block_overlap configure the finite-tap FIR
%   realization of the linear-phase (i.e. timing) correction; see
%   apply_block_fdpe_filter.
%
%   Per the receiver-structure table in Tex_Code/tex_files/
%   04_mitigation.tex, timing recovery is a single receiver structure of
%   order 1: it jointly compensates a0 AND a1 = theta^comp_t(f) = a0_t +
%   a1_t*f. 'phase_based' realizes this as one joint windowed_linear_fit.m
%   fit of the true LO phase; 'data_aided' and 'blind' both instead use a
%   named, independent estimator for a0 (CPR) and a1 each -- see their own
%   comparison below and in the private/ files for why.
%
%   cfg.timing_recovery_mode selects the estimator:
%     'phase_based' - Ideal, genie-aided: one joint windowed_linear_fit.m
%                     fit of the true LO phase Rx_phi, downsampled by
%                     cfg.oversampling_factor. Requires Rx_phi, ignores
%                     Tx_symbols and Rx_symbols_up.
%     'data_aided'  - cfg.timing_recovery_data_aided_algorithm selects the
%                     a1 estimator (a0 is always CPR's 'data_aided' IDR
%                     estimate; see the a0/a1 decomposition below -- a0
%                     turns out not to matter):
%                       'xcorr_fft' (only option, ~1.6% above model at the
%                          reference parameters in experiments/
%                          compare_timing_recovery_modes.m) -- CPR (order
%                          0) precorrection, then a feedforward block
%                          cross-correlation/FFT phase-slope estimate for
%                          a1 over +/-cfg.timing_recovery_akf_length lags;
%                          see private/estimate_data_aided_timing_slope.m,
%                          following Many_Iterations_Clean_TGN_
%                          Comparion_Mitigation.m and KnowledgeDataBase/
%                          EEPN_distortion_distribution_power/
%                          TGN_Timing_Investigation.m. Sensitive to
%                          cfg.timing_recovery_akf_length: a classic
%                          bias-variance tradeoff, minimized around 20-50
%                          lags (default 30); too few lags is noisy, too
%                          many and the local-linear phase-vs-frequency
%                          approximation breaks down again. Also sensitive
%                          to cfg.timing_recovery_xcorr_block_length
%                          (kept separate from cfg.compensation_block_
%                          length -- see private/estimate_data_aided_
%                          timing_slope.m for why): minimized around
%                          400-600 symbols (default 450); the old shared
%                          default of 1000 left this ~4.7% above model
%                          instead of ~1.6% (verified via a0/a1
%                          decomposition -- see below -- that this gap is
%                          entirely a1 estimation noise, roughly uniform
%                          across percentiles up to 99.99%, not a
%                          residual a0/phase error).
%                     Requires Tx_symbols, ignores Rx_phi and Rx_symbols_up.
%     'blind'       - Mirrors 'data_aided's a0/a1 split: always a blind a0
%                     (CPR's 'blind' mode, i.e. blind_phase_search.m/BPS)
%                     instead of CPR's 'data_aided' IDR, then
%                     cfg.timing_recovery_blind_algorithm selects the a1
%                     estimator:
%                       'symbolsync' (default, backward-compatible) -- a
%                          decision-directed comm.SymbolSynchronizer
%                          ('Zero-Crossing (decision-directed)') tracks
%                          the residual order-1 timing error; see
%                          private/estimate_blind_timing_slope_symbolsync.m.
%                          A continuously-running PLL, unlike xcorr_fft's
%                          feedforward block estimator; found to have an
%                          inherent noise floor around ~15% above model at
%                          the reference parameters (cfg.CPR_BPS_num_test_
%                          phases=32), only partially reducible (~10%) by
%                          retuning cfg.timing_recovery_blind_symbolsync_
%                          loop_bandwidth/_damping_factor or externally
%                          smoothing its tau output -- neither loop
%                          retuning nor a fair Mueller-Muller comparison
%                          beat this, see git history / project notes for
%                          the investigation.
%                       'xcorr' -- the SAME feedforward block cross-
%                          correlation + FFT phase-slope-fit algorithm as
%                          'data_aided'/xcorr_fft (private/estimate_blind_
%                          timing_slope_xcorr.m), but cross-correlating
%                          against per-symbol hard decisions instead of
%                          the true Tx_symbols, so it stays genuinely
%                          blind. Uses its own cfg.timing_recovery_blind_
%                          xcorr_akf_length/_block_length (kept separate
%                          from the data_aided values for the same reason
%                          cfg.timing_recovery_xcorr_block_length is kept
%                          separate from cfg.compensation_block_length --
%                          see estimate_data_aided_timing_slope.m). This
%                          estimator was found to be far more sensitive to
%                          BPS's angular quantization (cfg.CPR_BPS_num_
%                          test_phases) than the 'symbolsync' a1 estimator
%                          is: BPS's coarse default (32 trial angles)
%                          produces a smooth, highly autocorrelated bias
%                          (not just added noise) that this estimator
%                          cannot distinguish from the true a1 signal it
%                          is trying to extract, even though that same
%                          bias barely shows up in CPR's own (spectrally
%                          blind, variance-only) error-power comparison.
%                          Raising cfg.CPR_BPS_num_test_phases (via
%                          cfg.timing_recovery_blind_bps_num_test_phases,
%                          applied only to this a0 precorrection, not
%                          globally) to 128-512 closes nearly all of the
%                          gap: at the reference parameters, B=512 with
%                          akf_length=15/block_length=450 matched xcorr_
%                          fft's error power almost exactly (~1.7% above
%                          model, vs. ~9-15% for every 'symbolsync'
%                          variant tried); B=128 (the current default,
%                          chosen as a compute/accuracy tradeoff) reaches
%                          ~2.4%. A second BPS pass on the timing-
%                          corrected signal was tried and did not help
%                          (the bias is structural, not reduced by
%                          cleaner input).
%                     In both sub-algorithms, Tx_symbols is used only once,
%                     inside CPR's 'blind' mode, to resolve blind_phase_
%                     search.m's inherent pi/2 QAM rotational ambiguity
%                     (private/resolve_phase_ambiguity.m) -- never to
%                     track a0 or a1. 'symbolsync' additionally requires
%                     Rx_symbols_up; 'xcorr' does not. Both ignore Rx_phi.
%
%   Pass [] for Rx_symbols_up, Tx_symbols or Rx_phi when the selected
%   mode does not use them.
%
%   Sim(phase_based) vs. Model gap: with cfg.compensation_filter_taps at
%   its old default of 15, 'phase_based' showed a persistent ~3% higher
%   simulated error power than calculate_EEPN_distortion_power_
%   timing_recovery's prediction (2.798e-3 vs. 2.713e-3 on the reference
%   parameters). Sweeping compensation_filter_taps (5 to 250, genie a0/a1
%   held fixed) closes this monotonically and saturates almost exactly at
%   the model value around 60-120 taps (60: 2.728e-3, 120: 2.726e-3) --
%   see experiments/compare_timing_recovery_modes.m, whose default is now
%   60. This is a filter-length/time-resolution effect, not a 1sps-vs-2sps
%   bandwidth limitation: apply_block_fdpe_filter's scale = half/taps
%   keeps the covered CD-memory frequency range fixed regardless of taps,
%   so more taps only give the FIR filter more time-domain support to
%   represent the ideal ramp. A compensation-at-2sps variant was tested
%   (a0 upsampled by repelem, filter taps doubled to keep the same
%   physical filter duration, applied to Rx_symbols_up before
%   downsampling) and did not help (3.470e-3, worse than the 1sps/15-taps
%   baseline) -- consistent with the model's own frequency support being
%   bounded to the symbol-rate Nyquist band via the tau = lambda^2/c*D*L*f
%   substitution in Tex_Code/tex_files/06_statistial_analysis.tex, so
%   there is no missing bandwidth at 1sps for 2sps to recover. The same
%   taps sweep also closes part (not all) of the larger data_aided gap
%   (xcorr_fft: 2.947e-3 at 15 taps to 2.915e-3 at 60 taps); the remaining
%   gap there is estimation noise, not the filter length -- but it is
%   entirely a1, not a0. Swapping a0/a1 independently between the genie
%   (Rx_phi-based) and data-aided estimates (60 taps throughout) shows
%   genie-a0+genie-a1 = 2.7283e-3 and data-aided-a0+genie-a1 = 2.7283e-3
%   (identical to 4 significant figures; same pattern for xcorr_fft:
%   2.9176e-3 vs. 2.9152e-3) -- CPR's data-aided IDR estimate of a0 is
%   essentially exact at the reference SNR (1300 dB), so the entire
%   remaining data_aided gap traces to how well xcorr_fft estimates a1;
%   see cfg.timing_recovery_akf_length above for how much that can be
%   tuned, and how far it goes. The 'blind' mode's CPR-based a0 is exact
%   in the same sense (see CPR.m); its comm.SymbolSynchronizer-based a1
%   has cfg.timing_recovery_blind_symbolsync_loop_bandwidth/
%   _damping_factor/_scale as its own tunable parameters, calibrated the
%   same way as the data-aided symbolsync case was (see private/
%   estimate_blind_timing_slope_symbolsync.m).
%
%   Rare large excursions in Sim/Model error power over symbol index
%   (e.g. brief spikes) are genuine, model-predicted heavy-tail events of
%   the underlying Wiener LO phase process -- both Model and
%   Sim(phase_based) peak together at the same symbol indices -- not a
%   simulation artifact.
%
%   Rx_symbols_TR is a column vector of symbol-rate compensated symbols;
%   samples inside the first/last block are left at zero (see
%   apply_block_fdpe_filter) and fall inside the region that
%   cfg.discard_symbols_analysis removes from every analysis in this
%   codebase. EEPN_power is the model's instantaneous distortion power in
%   'phase_based' mode; no genie-free analogue exists for the other
%   modes, so it is returned empty there (compare simulated error power
%   via estimate_moving_error_power instead). phase_fit exposes the a0/a1
%   values used for the derotation and filter construction, in every
%   mode.

    switch cfg.timing_recovery_mode
        case 'phase_based'
            phase_sequence = Rx_phi(1:cfg.oversampling_factor:end);
            [EEPN_power, fit] = windowed_linear_fit(phase_sequence, cfg);
            a0 = fit.phase_estimate;
            a1 = fit.slope;
            half = fit.half_window;

        case 'data_aided'
            EEPN_power = [];
            switch cfg.timing_recovery_data_aided_algorithm
                case 'xcorr_fft'
                    cfg_CPR = cfg;
                    cfg_CPR.CPR_mode = 'data_aided';
                    [~, a0] = CPR(Rx_symbols, Tx_symbols, [], cfg_CPR);
                    Rx_symbols_CPR0 = Rx_symbols(:) .* exp(-1j*a0(:));
                    half = ceil(cfg.CD_memory/2);
                    a1 = estimate_data_aided_timing_slope(Rx_symbols_CPR0, Tx_symbols, half, cfg);

                otherwise
                    error('timing_recovery:UnknownDataAidedAlgorithm', ...
                        'Unknown cfg.timing_recovery_data_aided_algorithm "%s".', ...
                        cfg.timing_recovery_data_aided_algorithm);
            end

        case 'blind'
            EEPN_power = [];
            blind_algorithm = 'symbolsync';
            if isfield(cfg, 'timing_recovery_blind_algorithm')
                blind_algorithm = cfg.timing_recovery_blind_algorithm;
            end
            switch blind_algorithm
                case 'symbolsync'
                    cfg_CPR = cfg;
                    cfg_CPR.CPR_mode = 'blind';
                    [~, a0] = CPR(Rx_symbols, Tx_symbols, [], cfg_CPR);
                    half = ceil(cfg.CD_memory/2);
                    a1 = estimate_blind_timing_slope_symbolsync(Rx_symbols, Rx_symbols_up, Tx_symbols, cfg);

                case 'xcorr'
                    cfg_CPR = cfg;
                    cfg_CPR.CPR_mode = 'blind';
                    if isfield(cfg, 'timing_recovery_blind_bps_num_test_phases')
                        cfg_CPR.CPR_BPS_num_test_phases = cfg.timing_recovery_blind_bps_num_test_phases;
                    end
                    [~, a0] = CPR(Rx_symbols, Tx_symbols, [], cfg_CPR);
                    Rx_symbols_CPR0 = Rx_symbols(:) .* exp(-1j*a0(:));
                    half = ceil(cfg.CD_memory/2);
                    a1 = estimate_blind_timing_slope_xcorr(Rx_symbols_CPR0, half, cfg);

                otherwise
                    error('timing_recovery:UnknownBlindAlgorithm', ...
                        'Unknown cfg.timing_recovery_blind_algorithm "%s".', blind_algorithm);
            end

        otherwise
            error('timing_recovery:UnknownMode', ...
                'Unknown cfg.timing_recovery_mode "%s".', cfg.timing_recovery_mode);
    end

    Rx_symbols_order0_compensated = Rx_symbols(:) .* exp(-1j*a0(:));
    coefficients = a1(:).';
    Rx_symbols_TR = apply_block_fdpe_filter(Rx_symbols_order0_compensated, coefficients, half, cfg);

    if nargout > 2
        phase_fit.phase_estimate = a0(:);
        phase_fit.slope = a1(:);
        phase_fit.half_window = half;
    end
end
