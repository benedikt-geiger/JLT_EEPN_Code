function [Rx_symbols_TR, EEPN_power, phase_fit] = timing_recovery(Rx_symbols, Rx_symbols_up, Tx_symbols, Rx_phi, cfg)
%TIMING_RECOVERY Phase-based, data-aided or blind timing compensation.
% Blind algorithms: 'symbolsync' (default), 'xcorr' (legacy),
% 'xcorr_iterative' (continuous phase refinement and decision feedback).
% Use configs/timing_recovery_preset for the validated receiver settings.
% Tx_symbols only resolves the global QAM phase ambiguity in the new blind
% mode; pass [] to operate without a reference. Rx_phi is unused in blind mode.
% EEPN_power is available only in phase_based mode. phase_fit contains the
% applied phase and slope; iterative mode adds diagnostics and valid_range.
% All modes leave filter-edge samples at zero. Exclude these from analysis.
% Optional timing_recovery_cutoff_hz applies the same ideal timing low-pass
% to every mode (also inside every iterative feedback round). Zero retains DC.
% See docs/timing_recovery.md for the validation and configuration details.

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

                case 'xcorr_iterative'
                    cfg_CPR = cfg;
                    cfg_CPR.CPR_mode = 'blind';
                    if isfield(cfg, 'timing_recovery_blind_bps_num_test_phases')
                        cfg_CPR.CPR_BPS_num_test_phases = cfg.timing_recovery_blind_bps_num_test_phases;
                    end
                    [~, a0] = CPR(Rx_symbols, Tx_symbols, [], cfg_CPR);
                    half = ceil(cfg.CD_memory/2);
                    [Rx_symbols_TR, a0, a1, detail] = iterative_xcorr_recovery(Rx_symbols, a0, half, cfg);
                    phase_fit = struct('phase_estimate', a0, 'slope', a1, ...
                        'half_window', half, 'diagnostics', detail);
                    return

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

    rawSlope = a1;
    a1 = bandlimit_timing_slope(a1,cfg);
    if strcmp(cfg.timing_recovery_mode,'phase_based') && isfield(cfg,'timing_recovery_cutoff_hz')
        windowLength = fit.window_end-fit.window_start+1;
        EEPN_power = EEPN_power + (windowLength.^2-1)/12.*(rawSlope-a1).^2;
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
