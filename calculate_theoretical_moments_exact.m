function [mu, v] = calculate_theoretical_moments_exact(cfg, scheme, method)
%CALCULATE_THEORETICAL_MOMENTS_EXACT Mean and variance of the instantaneous
%EEPN distortion power for LO phase cancellation, CPR, or order-m
%polynomial compensation.
%   [mu, v] = calculate_theoretical_moments_exact(cfg, scheme, method)
%   returns the mean mu (rad^2) and the variance v (rad^4) of
%   sigma2_EEPN(l) of the models
%   calculate_EEPN_distortion_power_LO_phase_cancellation.m,
%   calculate_EEPN_distortion_power_CPR.m and
%   calculate_EEPN_distortion_power_full_compensation.m (interior, i.e.
%   away from the sequence boundaries), i.e. mu = sigma^2 tr(A) and
%   v = 2 sigma^4 tr(A^2) with the Gram matrix A of the scheme.
%
%   scheme: 'LO_phase_cancellation' | 'CPR' | 'full_compensation'
%           ('full_compensation' uses the order m = cfg.compensation_order;
%           m = 0 is CPR, m = 1 the timing-recovery model).
%   method: 'exact' (default) - exact for the discrete model, via
%               calculate_theoretical_akf.m: mu = sigma^2 tr(A) and
%               v = akf(0) - mu^2. No eigenvalue truncation, any order m.
%           'closed_form' - formulas of 99_apdx_eigenvalues.tex:
%               LO-PC and CPR: exact closed forms of the discrete model;
%               order m: continuum approximation with N' = CD_memory + 1
%               (akf_derivations.tex eq:mu_m, eq:var_m; relative error
%               O(1/N'^2)). m may be non-integer here (smooth guide curve).
%   cfg:    needs cfg.CD_memory (even), cfg.linewidth, cfg.symbol_rate
%           (and cfg.compensation_order for 'full_compensation').
%
%   The sigma^2 = 2*pi*linewidth/symbol_rate scaling is the same as in
%   calculate_theoretical_moments.m. Moments normalized to sigma^2 N' and
%   (sigma^2 N')^2 are independent of the setup (see Tab. overview in
%   Code/Derivations/akf_derivations.tex).

    if nargin < 3 || isempty(method)
        method = 'exact';
    end

    switch method
        case 'exact'
            [akf, mu] = calculate_theoretical_akf(0, cfg, scheme);
            v = akf - mu^2;
        case 'closed_form'
            N = cfg.CD_memory;
            Np = N + 1;
            sigma2 = 2*pi*cfg.linewidth/cfg.symbol_rate;
            switch scheme
                case 'LO_phase_cancellation'
                    mu = sigma2*N*(N + 2)/(4*Np);
                    v = sigma2^2*N*(N + 2)*(N^2 + 2*N + 4)/(24*Np^2);
                case 'CPR'
                    mu = sigma2*N*(N + 2)/(6*Np);
                    v = sigma2^2*N*(N + 2)*(2*N^2 + 4*N + 9)/(90*Np^2);
                case 'full_compensation'
                    m = cfg.compensation_order;
                    mu = sigma2*Np*(m + 1)/(2*(2*m + 1)*(2*m + 3));
                    v = sigma2^2*Np^2*(2*m^2 + 5*m + 4)/(4*(2*m + 1)^2*(2*m + 3)^2*(2*m + 5));
                otherwise
                    error('calculate_theoretical_moments_exact:UnknownScheme', ...
                        'Unknown scheme "%s".', scheme);
            end
        otherwise
            error('calculate_theoretical_moments_exact:UnknownMethod', ...
                'Unknown method "%s" (use ''exact'' or ''closed_form'').', method);
    end
end
