function psd = fdpe_component_continuum_psd(p, nu, tau_CD, linewidth)
%FDPE_COMPONENT_CONTINUUM_PSD PSD of the FDPE component b_{l,p} for N_CD >> 1 (paper Sec. IV-B).
%   psd = eepn.theory.fdpe_component_continuum_psd(p, nu, tau_CD, linewidth) returns
%   S_{b_p}(nu) = (2p+1) j_p(pi nu tau_CD)^2 S_phi(nu) with S_phi(nu) = Delta_nu/(2 pi nu^2), the
%   two-sided PSD per Hz at the temporal frequencies nu, and the spherical Bessel function j_p.

    x = pi*nu*tau_CD;
    spherical_bessel = sqrt(pi./(2*x)).*besselj(p + 0.5, x);
    psd = (2*p + 1)*spherical_bessel.^2*linewidth./(2*pi*nu.^2);
end
