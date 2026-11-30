function distortion_power = model_distortion_power(Rx_phi, cfg, scheme)
%MODEL_DISTORTION_POWER EEPN distortion power of the TGN model for one compensation scheme.
%   distortion_power = eepn.theory.model_distortion_power(Rx_phi, cfg, scheme) returns
%   sigma2_EEPN,l for every symbol (column) from the oversampled LO phase Rx_phi, for a scheme name
%   of eepn.theory.compensation_order. It depends only on the LO phase, not on how a receiver
%   realizes the compensation, so it serves genie-aided, data-aided and blind simulations alike.
%   It calls the same calculate_EEPN_distortion_power_* function that the receivers use internally
%   in their genie-aided mode. No background noise, no samples discarded.

    P = eepn.theory.compensation_order(scheme);
    if isnan(P)
        distortion_power = calculate_EEPN_distortion_power_LO_phase_cancellation(Rx_phi, cfg);
    elseif P == 0
        distortion_power = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
    elseif P == 1
        % timing_recovery adds the residual of a timing low-pass to its model output; this model has none.
        if isfield(cfg, 'timing_recovery_cutoff_hz')
            error('eepn:theory:timingLowPass', ...
                'cfg.timing_recovery_cutoff_hz is set; use the model output of timing_recovery instead.');
        end
        distortion_power = calculate_EEPN_distortion_power_timing_recovery(Rx_phi, cfg);
    else
        cfg.compensation_order = P;
        distortion_power = calculate_EEPN_distortion_power_full_compensation(Rx_phi, cfg);
    end
    distortion_power = distortion_power(:);
end
