function mean_normalized = tracking_mean_distortion_power(nu_TR_tau_CD)
%TRACKING_MEAN_DISTORTION_POWER Mean EEPN distortion power when timing recovery tracks b_{l,1} up to nu_TR.
%   mean_normalized = eepn.theory.tracking_mean_distortion_power(nu_TR_tau_CD) returns
%   E{sigma2_EEPN,l}/(2 pi Delta_nu tau_CD) = 1/15 + 3/(2 pi) int_{pi nu_TR tau_CD}^inf j_1(x)^2/x^2 dx
%   for an ideal low-pass on the timing component (cut-off nu_TR, normalized frequency nu_TR*tau_CD,
%   N_CD >> 1): the components of order p >= 2 (1/15) plus the untracked part of b_{l,1}. It falls from
%   1/6 (CPR, nu_TR -> 0) to 1/15 (TR, nu_TR -> inf). Elementwise in nu_TR_tau_CD.

    spherical_bessel_1 = @(x) sin(x)./x.^2 - cos(x)./x;
    integrand = @(x) spherical_bessel_1(x).^2./x.^2;
    mean_normalized = zeros(size(nu_TR_tau_CD));
    for k = 1:numel(nu_TR_tau_CD)
        mean_normalized(k) = 1/15 + 3/(2*pi)*integral(integrand, pi*nu_TR_tau_CD(k), Inf, 'RelTol', 1e-10, 'AbsTol', 1e-14);
    end
end
