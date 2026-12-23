function cfg = realization_receiver_config(cfg)
%REALIZATION_RECEIVER_CONFIG Estimator settings of the realized (data-aided and blind) compensation, paper Sec. VII-B, Tab. III.
%   cfg = realization_receiver_config(cfg) adds to cfg the window lengths, numbers of correlation lags
%   and iteration counts of the data-aided and blind estimators of CPR and of the compensation of
%   order P >= 1, and the compensation filter of the realization (241 taps, update every 128 symbols).
%   It overrides the filter settings of paper_receiver_config. All orders P >= 1, including the timing
%   recovery (P = 1, scheme 'TR'), use one realization ('components', full_compensation.m), also
%   genie-aided; the genie-aided CPR does not use these settings.

    % CPR: IDR / blind phase search
    cfg.CPR_window_length = 256;
    cfg.CPR_BPS_num_test_phases = 8;

    % Compensation of order P >= 1 (P = 1: timing recovery)
    cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';
    % One realization for genie, data-aided and blind: FDPE components b_{l,p} in the orthonormal basis,
    % estimated over N_est symbols every 128 symbols with Q correlation lags (full_compensation.m).
    cfg.full_compensation_realization = 'components';
    cfg.full_compensation_akf_length = 15;
    cfg.full_compensation_estimation_window = 512;
    cfg.full_compensation_estimation_hop = 128;
    cfg.full_compensation_blind_feedback_rounds = 2;

    % Compensation filter: 2*120+1 taps, block length 512 with overlap 0.75 -> update every 128 symbols,
    % the same interval as the estimation (full_compensation_estimation_hop), so that every estimate is
    % applied once; the guard of (512-128)/2 = 192 symbols covers the 120 one-sided taps.
    cfg.compensation_filter_taps = 120;
    cfg.compensation_block_length = 512;
    cfg.compensation_block_overlap = 0.75;
end
