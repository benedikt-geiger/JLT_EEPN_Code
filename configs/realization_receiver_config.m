function cfg = realization_receiver_config(cfg)
%REALIZATION_RECEIVER_CONFIG Estimator settings of the realized (data-aided and blind) compensation, paper Sec. IX.
%   cfg = realization_receiver_config(cfg) adds to cfg the window lengths, numbers of correlation lags
%   and iteration counts of the data-aided and blind estimators of CPR, timing recovery and the
%   compensation of order P >= 2, and the compensation filter of the realization (241 taps, update
%   every 250 symbols). It overrides the filter settings of paper_receiver_config. Genie-aided
%   receivers do not use these settings.

    % CPR: IDR / blind phase search
    cfg.CPR_window_length = 500;
    cfg.CPR_BPS_num_test_phases = 8;

    % Timing recovery (P = 1): estimation window and Q correlation lags
    cfg.timing_recovery_data_aided_algorithm = 'xcorr_fft';
    cfg.timing_recovery_xcorr_block_length = 450;
    cfg.timing_recovery_akf_length = 15;
    cfg.timing_recovery_blind_algorithm = 'xcorr_iterative';
    cfg.timing_recovery_blind_bps_num_test_phases = 8;
    cfg.timing_recovery_blind_xcorr_block_length = 450;
    cfg.timing_recovery_blind_xcorr_akf_length = 15;
    cfg.timing_recovery_initial_phase_passes = 2;
    cfg.timing_recovery_iterations = 2;

    % Compensation of order P >= 2
    cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';
    cfg.full_compensation_akf_length = 15;
    cfg.full_compensation_blind_gn_iterations = 8;
    cfg.full_compensation_blind_lm_damping = 1e-5;

    % Compensation filter: one-sided taps, block length 500 with overlap 0.5 -> update every 250 symbols
    cfg.compensation_filter_taps = 120;
    cfg.compensation_block_length = 500;
    cfg.compensation_block_overlap = 0.5;
end
