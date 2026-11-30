function code_mode = receiver_code_mode(mode)
%RECEIVER_CODE_MODE Mode name of the receiver functions (CPR, timing_recovery, full_compensation) for a paper mode.
%   code_mode = eepn.rx.receiver_code_mode(mode) maps 'genie' to 'phase_based' (compensation from the
%   known LO phase) and keeps 'data_aided' and 'blind'.

    switch mode
        case 'genie'
            code_mode = 'phase_based';
        case {'data_aided', 'blind'}
            code_mode = mode;
        otherwise
            error('eepn:rx:unknownMode', 'Unknown mode "%s" (expected genie, data_aided or blind).', mode);
    end
end
