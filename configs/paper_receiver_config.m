function cfg = paper_receiver_config(cfg)
%PAPER_RECEIVER_CONFIG Pulse shaping and genie-aided receiver settings shared by the paper simulations.
%   cfg = paper_receiver_config(cfg) adds the transmitter/receiver settings that are the same in all
%   full-chain paper figures to cfg, e.g. the output of system_config. It does not touch the physical
%   system parameters. The script still sets what differs between figures (mod_order,
%   num_transmission_symbols, compensation_order, block_length_SNR_evaluation) and then calls
%   init_parameter.

    cfg.oversampling_factor = 2;
    cfg.RRC_roll_off = 0.01;                % RRC pulse shape (transmitter and matched filter)
    cfg.RRC_span = 200;                     % in symbols

    % Genie-aided receivers: compensation from the known LO phase (paper Sec. V).
    cfg.CPR_mode = 'phase_based';
    cfg.timing_recovery_mode = 'phase_based';
    cfg.full_compensation_mode = 'phase_based';

    % Overlap-add FIR filter of the compensation of order P.
    cfg.compensation_filter_taps = 60;      % one-sided taps
    cfg.compensation_block_length = 1000;
    cfg.compensation_block_overlap = 0.95;
end
