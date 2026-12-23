function [Rx_symbols_full, EEPN_power, phase_fit] = full_compensation(Rx_symbols, Tx_symbols, Rx_phi, cfg)
%FULL_COMPENSATION Reverse the local order-m FDPE, in one of several
%modes (cfg.full_compensation_mode).
%   Rx_symbols is the symbol-rate receive signal (after CD compensation,
%   matched filtering and downsampling). cfg.compensation_order sets the
%   polynomial order m (Ntilde in the paper notation).
%   cfg.compensation_filter_taps, cfg.compensation_block_length and
%   cfg.compensation_block_overlap configure the finite-tap FIR
%   realization of the order 1..m terms for every mode except
%   'data_aided'/'xcorr_fft' (which builds and applies its own filter
%   directly, see below); see apply_block_fdpe_filter.
%
%   As in timing_recovery.m (the order-1 special case), there is no
%   separate CPR pre-stage: this is one receiver structure of order m
%   that jointly compensates a0..am, theta^comp_t(f) = sum_{n=0}^m
%   a^(n)_t*f^n (Tex_Code/tex_files/04_mitigation.tex).
%
%   cfg.full_compensation_mode selects the estimator:
%     'phase_based' - Ideal, genie-aided: one joint windowed_polynomial_
%                     fit.m fit of the true LO phase Rx_phi, downsampled
%                     by cfg.oversampling_factor (the same engine behind
%                     calculate_EEPN_distortion_power_full_compensation,
%                     called here directly rather than through that model
%                     function). Requires Rx_phi, ignores Tx_symbols.
%     'data_aided'  - cfg.full_compensation_data_aided_algorithm selects
%                     between two estimators for a1..am:
%                       'xcorr_fft' (recommended; see private/apply_data_
%                          aided_full_compensation_filter.m) -- CPR
%                          (order 0) precorrection, then a feedforward
%                          block cross-correlation/FFT phase-curve fit
%                          (degree cfg.compensation_order, over
%                          +/-cfg.full_compensation_akf_length lags --
%                          kept separate from timing_recovery.m's
%                          cfg.timing_recovery_akf_length) is built and
%                          applied AS A FILTER DIRECTLY ON ITS OWN
%                          +/-cfg.full_compensation_akf_length lag grid,
%                          unlike every other estimator here, which goes
%                          through apply_block_fdpe_filter's coefficients/
%                          half/taps convention (rescaling a fit to
%                          represent the full CD-memory window, +/-half,
%                          with a short cfg.compensation_filter_taps-tap
%                          filter). An earlier version of this algorithm
%                          used that same rescaling, extrapolating a fit
%                          only valid within +/-cfg.full_compensation_
%                          akf_length lags out to +/-half (often >100x):
%                          harmless for order 1 (where it was originally
%                          validated, as timing_recovery.m's 'xcorr_fft'),
%                          but for order >= 2 it amplified fit noise by
%                          (half/AKF_length)^p and made the simulated
%                          error power INCREASE with cfg.compensation_
%                          order -- the opposite of what a correctly
%                          nested estimator must do (order-(m+1) can
%                          always reproduce order-m by construction, so
%                          the achievable error can only decrease or stay
%                          flat as order grows; this holds for the true
%                          a1..am and for 'blind', neither of which do
%                          this rescaling).
%                          Building the filter directly on its own fitted
%                          grid instead (following the reference approach
%                          in KnowledgeDataBase/MasterThesis/
%                          EEPN_for_OFC.m, e.g. its "CD hoeherer Ordnung +
%                          Timing + Phase" section) fixes this: at
%                          cfg.full_compensation_akf_length = 50 (the
%                          reference default), simulated error power now
%                          decreases monotonically with order (3.06e-3 at
%                          order 1 to 9.10e-4 at order 10), each within
%                          about 1.1x-1.6x of the model (calculate_EEPN_
%                          distortion_power_full_compensation) -- see
%                          experiments/compare_full_compensation_modes.m
%                          for the full sweep.
%                     Requires Tx_symbols, ignores Rx_phi.
%     'blind'       - CPR (cfg.CPR_mode forced to 'blind') removes a0,
%                     then a parametric, constellation-distance-based
%                     Gauss-Newton search (the same guiding principle as
%                     CMA/MMA blind equalization, but applied to this
%                     codebase's own a1..am parametrization instead of a
%                     general FIR equalizer) estimates a1..am; see
%                     private/estimate_blind_full_compensation_
%                     coefficients.m. cfg.full_compensation_blind_
%                     gn_iterations and cfg.full_compensation_blind_
%                     lm_damping configure it. Requires Tx_symbols only
%                     to resolve CPR's blind mode's inherent pi/2 QAM
%                     ambiguity once (see CPR.m), not to track anything;
%                     ignores Rx_phi. The Gauss-Newton solve is done in
%                     coefficients normalized by half.^p, not raw a_p, to
%                     avoid the same catastrophic ill-conditioning noted
%                     for 'data_aided' above -- without it, convergence
%                     collapses (all a_p come out ~uncorrelated with the
%                     true values) for order above ~2-3; see private/
%                     estimate_blind_full_compensation_coefficients.m.
%                     This scales gracefully with order (see experiments/
%                     compare_full_compensation_modes.m for the sweep):
%                     absolute error 2.73e-3 at order 2 down to 1.91e-3
%                     at order 10. Correlation with the true a_p is much
%                     stronger for odd orders (p=1: 0.78, p=3: 0.54,
%                     p=5: 0.46) than even orders (p=2: -0.12, p=4: 0.07,
%                     p=6: 0.09), i.e. the constellation-distance cost
%                     resolves antisymmetric (odd) phase-ramp components
%                     much better than symmetric (even) ones -- yet the
%                     overall error still improves with order, so this
%                     asymmetry is a target for future refinement, not a
%                     blocker.
%
%   cfg.full_compensation_realization = 'components' (paper Sec. VII-B; set by
%   configs/realization_receiver_config.m) replaces all of the above by one
%   realization: the FDPE components b_{l,p}, p = 1..P, in the orthonormal
%   basis psi_p (eepn.theory.orthonormal_polynomial_basis) and one common
%   compensator (private/apply_fdpe_component_filter.m: derotation by the
%   compensated phase at the band center, FIR all-pass with
%   2*cfg.compensation_filter_taps+1 taps, block-wise update). The modes differ
%   only in the components: 'phase_based' projects the LO phase
%   (private/fdpe_components_genie.m); 'data_aided' estimates them from the
%   cross-correlation with the transmitted symbols over an estimation window
%   of cfg.full_compensation_estimation_window symbols, every
%   cfg.full_compensation_estimation_hop symbols, with
%   cfg.full_compensation_akf_length lags (private/estimate_fdpe_components_
%   xcorr.m); 'blind' does the same with decisions after the blind CPR chain
%   and repeats decision, phase refinement and estimation
%   cfg.full_compensation_blind_feedback_rounds times. In every mode, the optional
%   cfg.full_compensation_cutoff_hz low-passes the components of order 1..P
%   (private/lowpass_fdpe_components.m; for P = 1 the bandwidth-limited timing recovery).
%   This realization also serves the order P = 1: eepn.rx.compensate routes 'TR' here. Without the field, the
%   algorithms above are used unchanged.
%
%   Pass [] for Tx_symbols or Rx_phi when the selected mode does not use
%   them.
%
%   Rx_symbols_full is a column vector of symbol-rate compensated
%   symbols; samples inside the first/last block are left at zero (see
%   apply_block_fdpe_filter, or private/apply_data_aided_full_
%   compensation_filter.m for 'data_aided'/'xcorr_fft') and fall inside
%   the region that cfg.discard_symbols_analysis removes from every
%   analysis in this codebase. EEPN_power is the model's instantaneous
%   distortion power in 'phase_based' mode; no genie-free analogue exists
%   for the other modes, so it is returned empty there (compare simulated
%   error power via estimate_moving_error_power instead). phase_fit
%   exposes the coefficients used for the derotation and filter
%   construction, in every mode except 'data_aided'/'xcorr_fft' (which
%   builds its filter directly per block instead of a coefficients
%   array; phase_fit is returned empty there).

    order = cfg.compensation_order;

    if isfield(cfg, 'full_compensation_realization') && strcmp(cfg.full_compensation_realization, 'components')
        [Rx_symbols_full, phase_fit] = local_components_realization(Rx_symbols, Tx_symbols, Rx_phi, cfg, order);
        EEPN_power = [];
        return
    end

    switch cfg.full_compensation_mode
        case 'phase_based'
            phase_sequence = Rx_phi(1:cfg.oversampling_factor:end);
            [EEPN_power, fit] = windowed_polynomial_fit(phase_sequence, order, cfg);
            a0 = fit.coefficients(1, :).';
            coefficients = fit.coefficients(2:end, :);
            half = fit.half_window;

            Rx_symbols_order0_compensated = Rx_symbols(:) .* exp(-1j*a0(:));
            Rx_symbols_full = apply_block_fdpe_filter(Rx_symbols_order0_compensated, coefficients, half, cfg);

            if nargout > 2
                phase_fit.coefficients = [a0(:).'; coefficients];
                phase_fit.order = order;
                phase_fit.half_window = half;
            end

        case 'data_aided'
            EEPN_power = [];
            switch cfg.full_compensation_data_aided_algorithm
                case 'xcorr_fft'
                    cfg_CPR = cfg;
                    cfg_CPR.CPR_mode = 'data_aided';
                    [~, a0] = CPR(Rx_symbols, Tx_symbols, [], cfg_CPR);
                    Rx_symbols_CPR0 = Rx_symbols(:) .* exp(-1j*a0(:));

                    Rx_symbols_full = apply_data_aided_full_compensation_filter(Rx_symbols_CPR0, Tx_symbols, order, cfg);
                    phase_fit = [];

                otherwise
                    error('full_compensation:UnknownDataAidedAlgorithm', ...
                        'Unknown cfg.full_compensation_data_aided_algorithm "%s".', ...
                        cfg.full_compensation_data_aided_algorithm);
            end

        case 'blind'
            cfg_CPR = cfg;
            cfg_CPR.CPR_mode = 'blind';
            [~, a0] = CPR(Rx_symbols, Tx_symbols, [], cfg_CPR);
            Rx_symbols_CPR0 = Rx_symbols(:) .* exp(-1j*a0(:));

            half = ceil(cfg.CD_memory/2);
            coefficients = estimate_blind_full_compensation_coefficients(Rx_symbols_CPR0, order, half, cfg);
            EEPN_power = [];

            Rx_symbols_order0_compensated = Rx_symbols(:) .* exp(-1j*a0(:));
            Rx_symbols_full = apply_block_fdpe_filter(Rx_symbols_order0_compensated, coefficients, half, cfg);

            if nargout > 2
                phase_fit.coefficients = [a0(:).'; coefficients];
                phase_fit.order = order;
                phase_fit.half_window = half;
            end

        otherwise
            error('full_compensation:UnknownMode', ...
                'Unknown cfg.full_compensation_mode "%s".', cfg.full_compensation_mode);
    end
end

function [Rx_symbols_full, components] = local_components_realization(Rx_symbols, Tx_symbols, Rx_phi, cfg, order)
%LOCAL_COMPONENTS_REALIZATION Compensation of order P via the FDPE components b_{l,p} (paper Sec. VII-B).
%   All modes share one compensator (apply_fdpe_component_filter); they differ only in how the
%   components are obtained: from the LO phase (genie), from the transmitted symbols (data-aided),
%   or from decisions (blind). components returns the components used in the last compensation.

    switch cfg.full_compensation_mode
        case 'phase_based'
            components = lowpass_fdpe_components(fdpe_components_genie(Rx_phi, cfg, order), cfg);
            Rx_symbols_full = apply_fdpe_component_filter(Rx_symbols, components, cfg);

        case 'data_aided'
            cfg_CPR = cfg;
            cfg_CPR.CPR_mode = 'data_aided';
            [~, order0_phase] = CPR(Rx_symbols, Tx_symbols, [], cfg_CPR);
            components = estimate_fdpe_components_xcorr(Rx_symbols, Tx_symbols, order0_phase, cfg, order);
            Rx_symbols_full = apply_fdpe_component_filter(Rx_symbols, components, cfg);

        case 'blind'
            % Decision-directed: blind CPR gives the first decisions; each feedback round decides on the
            % compensated symbols, refines the phase with these decisions and estimates the components again.
            % Tx_symbols only resolve the phase ambiguity of the blind phase search (eepn.rx.blind_cpr_chain).
            [~, order0_phase] = eepn.rx.blind_cpr_chain(Rx_symbols, Tx_symbols, cfg);
            decided_symbols = eepn.rx.hard_decision(Rx_symbols(:).*exp(-1j*order0_phase), cfg.mod_order);
            components = estimate_fdpe_components_xcorr(Rx_symbols, decided_symbols, order0_phase, cfg, order);
            Rx_symbols_full = apply_fdpe_component_filter(Rx_symbols, components, cfg);
            cfg_CPR = cfg;
            cfg_CPR.CPR_mode = 'data_aided';
            for feedback_round = 1:cfg.full_compensation_blind_feedback_rounds
                decided_symbols = eepn.rx.hard_decision(Rx_symbols_full, cfg.mod_order);
                [~, order0_phase] = CPR(Rx_symbols, decided_symbols, [], cfg_CPR);
                components = estimate_fdpe_components_xcorr(Rx_symbols, decided_symbols, order0_phase, cfg, order);
                Rx_symbols_full = apply_fdpe_component_filter(Rx_symbols, components, cfg);
            end

        otherwise
            error('full_compensation:UnknownMode', ...
                'Unknown cfg.full_compensation_mode "%s".', cfg.full_compensation_mode);
    end
end
