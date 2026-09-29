function lambda = calculate_theoretical_eigenvalues_CPR(cfg)
%CALCULATE_THEORETICAL_EIGENVALUES_CPR Eigenvalues of the quadratic form
%behind the instantaneous EEPN distortion power after ideal CPR
%(order-0 phase compensation), for the symbol-rate discrete model.
%   lambda is unscaled by the Wiener increment variance; see
%   calculate_theoretical_ccdf.m for the scaling and CCDF evaluation.

    k = 1:cfg.CD_memory;
    lambda = 1 ./ (4 * (cfg.CD_memory+1) * sin(k*pi/(2*(cfg.CD_memory+1))).^2);
end
