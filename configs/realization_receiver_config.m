function cfg = realization_receiver_config(cfg)
%REALIZATION_RECEIVER_CONFIG Estimator settings of the realized (data-aided and blind) compensation, paper Sec. IX.
%   cfg = realization_receiver_config(cfg) adds to cfg the window lengths, numbers of correlation lags
%   and iteration counts of the data-aided and blind estimators of CPR, timing recovery and the
%   compensation of order P >= 2, and the compensation filter of the realization (241 taps, update
%   every 250 symbols). It overrides the filter settings of paper_receiver_config. The genie-aided
%   compensation of order P >= 2 uses the same compensator ('components' realization); the
%   genie-aided CPR and timing recovery do not use these settings.

    % CPR: IDR / blind phase search
    cfg.CPR_window_length = 500;
    cfg.CPR_BPS_num_test_phases = 8;

    % Timing recovery (P = 1): estimation window and Q correlation lags
    cfg.timing_recovery_data_aided_algorithm = 'xcorr_fft';
    cfg.timing_recovery_xcorr_block_length = 450;
    cfg.timing_recovery_akf_length = 15;
    cfg.timing_recovery_xcorr_alignment = 'center';   % estimate at the window center, interpolated in between
    cfg.timing_recovery_blind_algorithm = 'xcorr_iterative';
    cfg.timing_recovery_blind_bps_num_test_phases = 8;
    cfg.timing_recovery_blind_xcorr_block_length = 450;
    cfg.timing_recovery_blind_xcorr_akf_length = 15;
    cfg.timing_recovery_initial_phase_passes = 2;
    cfg.timing_recovery_iterations = 2;

    % Compensation of order P >= 2
    cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';
    % One realization for genie, data-aided and blind: FDPE components b_{l,p} in the orthonormal basis,
    % estimated over N_est symbols every 128 symbols with Q correlation lags (full_compensation.m).
    cfg.full_compensation_realization = 'components';
    cfg.full_compensation_akf_length = 15;
    cfg.full_compensation_estimation_window = 512;
    cfg.full_compensation_estimation_hop = 128;
    cfg.full_compensation_blind_feedback_rounds = 2;

    % Compensation filter: one-sided taps, block length 500 with overlap 0.5 -> update every 250 symbols
    cfg.compensation_filter_taps = 120;
    cfg.compensation_block_length = 500;
    cfg.compensation_block_overlap = 0.5;
end
