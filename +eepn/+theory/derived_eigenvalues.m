function lambda = derived_eigenvalues(cfg, scheme)
%DERIVED_EIGENVALUES Derived eigenvalues of the EEPN distortion power of one compensation scheme.
%   lambda = eepn.theory.derived_eigenvalues(cfg, scheme) returns the eigenvalues (unscaled by
%   sigma_ph^2) for a scheme name of eepn.theory.compensation_order ('LOPC', 'CPR', 'TR', 'AF<P>').
%   LO-PC and CPR are exact; TR and AF<P> use the asymptotic spherical-Bessel approximation of
%   calculate_theoretical_eigenvalues_compensation.

    P = eepn.theory.compensation_order(scheme);
    if isnan(P)
        lambda = calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg);
    elseif P == 0
        lambda = calculate_theoretical_eigenvalues_CPR(cfg);
    else
        lambda = calculate_theoretical_eigenvalues_compensation(cfg, P);
    end
end
