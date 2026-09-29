function lambda = calculate_theoretical_eigenvalues_compensation(cfg, order)
%CALCULATE_THEORETICAL_EIGENVALUES_COMPENSATION Eigenvalues of the
%quadratic form behind the instantaneous EEPN distortion power after
%order-m polynomial phase compensation, for the symbol-rate discrete
%model. Timing recovery is the order=1 case; full compensation uses
%order=cfg.compensation_order.
%   lambda is unscaled by the Wiener increment variance; see
%   calculate_theoretical_ccdf.m for that scaling and the CCDF
%   evaluation. Unlike the CPR/LO-PC eigenvalue families, this family is
%   additionally scaled by cfg.CD_memory here (matches the reference
%   derivation in KnowledgeDataBase/EEPN_distortion_distribution_power).

    lambda = cfg.CD_memory * [1./(4*get_spherical_bessel_zeros(order-1, 300).^2), ...
                               1./(4*get_spherical_bessel_zeros(order, 300).^2)];
end

function zeros_bessel = get_spherical_bessel_zeros(order, n)
%GET_SPHERICAL_BESSEL_ZEROS First n positive zeros of the spherical
%Bessel function of the first kind of the given order, found via
%sign-change bracketing followed by fzero on the equivalent ordinary
%Bessel function J_{order+1/2}.
    zeros_bessel = zeros(1, n);

    x = 1e-9;    % Starting point to avoid x=0
    step = 0.5;  % Step size to search for sign changes

    sph_jn = @(t) besselj(order + 0.5, t);

    for i = 1:n
        x_start = x;

        while sign(sph_jn(x_start)) == sign(sph_jn(x_start + step))
            x_start = x_start + step;

            if x_start > 1000
                break;
            end
        end

        zeros_bessel(i) = fzero(sph_jn, [x_start, x_start + step]);

        x = zeros_bessel(i) + 0.1;
    end
end
