function [autocovariance, mean_power] = exact_autocovariance(cfg, scheme)
%EXACT_AUTOCOVARIANCE Exact autocovariance C(dl) of the EEPN distortion power for one scheme.
%   [autocovariance, mean_power] = eepn.theory.exact_autocovariance(cfg, scheme) returns C(dl) for
%   dl = 0..N (column, N = cfg.CD_memory; C(dl) = 0 for |dl| >= N) and E{sigma2_EEPN,l}, from
%   calculate_theoretical_akf (exact for the discrete model). scheme is a name of
%   eepn.theory.compensation_order.

    P = eepn.theory.compensation_order(scheme);
    if isnan(P)
        acf_scheme = 'LO_phase_cancellation';
    elseif P == 0
        acf_scheme = 'CPR';
    else
        acf_scheme = 'full_compensation';
        cfg.compensation_order = P;
    end
    N = cfg.CD_memory;
    [acf, mean_power] = calculate_theoretical_akf(0:N, cfg, acf_scheme);
    autocovariance = acf(:) - mean_power^2;
    autocovariance(end) = 0;    % lag N: the windows no longer share an increment
end
