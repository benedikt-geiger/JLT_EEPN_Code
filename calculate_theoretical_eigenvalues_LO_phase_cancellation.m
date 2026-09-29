function lambda = calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg)
%CALCULATE_THEORETICAL_EIGENVALUES_LO_PHASE_CANCELLATION Eigenvalues of
%the quadratic form behind the instantaneous EEPN distortion power after
%LO phase cancellation, for the symbol-rate discrete model.
%   lambda is unscaled by the Wiener increment variance; see
%   calculate_theoretical_ccdf.m for the scaling and CCDF evaluation.

    k_half = 1:(cfg.CD_memory/2);
    lambda_half = 1 ./ (4 * (cfg.CD_memory+1) * cos(k_half*pi/(cfg.CD_memory+1)).^2);
    lambda = [lambda_half, lambda_half];
end
