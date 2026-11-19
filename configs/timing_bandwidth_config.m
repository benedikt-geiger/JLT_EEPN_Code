function cfg = timing_bandwidth_config(system_name, symbolCount)
%TIMING_BANDWIDTH_CONFIG Shared physical and legacy receiver settings for sweeps.
    if nargin < 1
        system_name = 'Terrestrial';
    end
    if nargin < 2
        symbolCount = 2e5;
    end
%% System configuration
% Physical link: ZR, ZRplus, Submarine or Terrestrial.
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters
cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = symbolCount;         % Number of modulation symbols per replication

cfg.CPR_window_length = 500;                % Data-aided CPR averaging window (used internally by 'blind' TR submodes)
cfg.CPR_mode = 'phase_based';               % CPR-only reference: genie CD-memory-window average, matching
% calculate_theoretical_eigenvalues_CPR's implicit window exactly (see
% CPR.m: 'phase_based' uses movmean(Rx_phi, cfg.CD_memory+1), same window
% the CPR eigenvalue theory assumes -- 'data_aided' instead uses the
% unrelated, much shorter cfg.CPR_window_length and would compare the
% wrong thing against the theory here).
cfg.CPR_BPS_num_test_phases = 8;
cfg.block_length_SNR_evaluation = 500;      % Moving-variance window for error-power estimation

cfg.compensation_filter_taps = 20;          % One-sided FIR taps for the block FDPE filter (see timing_recovery.m)
cfg.compensation_block_length = 1000;       % Block length for the overlap-add FDPE filter
cfg.compensation_block_overlap = 0.5;      % Block overlap ratio for the overlap-add FDPE filter

cfg.timing_recovery_akf_length = 30;                          % 'xcorr_fft' one-sided lags (see compare_timing_recovery_modes.m)
cfg.timing_recovery_blind_symbolsync_damping_factor = 0.907;  % comm.SymbolSynchronizer DampingFactor
cfg.timing_recovery_blind_bps_num_test_phases = 8;          % BPS trial angles feeding blind/symbolsync & blind/xcorr's a0
cfg.timing_recovery_blind_xcorr_akf_length = 15;              % 'blind'/'xcorr' one-sided lags

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);   % >= one filter block (the overlap-add filter leaves the first/last block half empty; matters for N_CD < 500, e.g. 'ZR')
cfg.timing_recovery_blind_symbolsync_scale = 0.54*2*pi/cfg.CD_memory;  % see timing_recovery.m


end
