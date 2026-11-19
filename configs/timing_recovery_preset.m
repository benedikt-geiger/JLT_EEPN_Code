function cfg = timing_recovery_preset(cfg, name)
%TIMING_RECOVERY_PRESET Apply a receiver preset without changing the channel.
% 'terrestrial_iterative' was validated for noise-free 16-QAM, 130 GBd,
% 115 kHz linewidth, roll-off 0.01 and CD memory 7308. Other links need validation.
    name = validatestring(name, {'terrestrial_iterative'});
    cfg.timing_recovery_receiver_preset = name;
    cfg.timing_recovery_mode = 'blind';
    cfg.timing_recovery_blind_algorithm = 'xcorr_iterative';
    cfg.CPR_window_length = 500;
    cfg.timing_recovery_blind_bps_num_test_phases = 8;
    cfg.timing_recovery_blind_xcorr_block_length = 450;
    cfg.timing_recovery_blind_xcorr_akf_length = 15;
    cfg.timing_recovery_initial_phase_passes = 2;
    cfg.timing_recovery_iterations = 2;
    cfg.compensation_filter_taps = 120;
    cfg.compensation_block_length = 500;
    cfg.compensation_block_overlap = 0.5;
end
