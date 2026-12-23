function [psd, autocovariance] = fdpe_component_psd(sigma2_ph, basis, orders, nu, T_sym)
%FDPE_COMPONENT_PSD Exact PSD of the FDPE components b_{l,p} of order p >= 1 (paper Sec. IV-B).
%   [psd, autocovariance] = eepn.theory.fdpe_component_psd(sigma2_ph, basis, orders, nu, T_sym)
%   The component of order p is the LO phase filtered with the sampled orthonormal polynomial
%   psi_p over the CD window (basis from eepn.theory.orthonormal_polynomial_basis); for p >= 1 it
%   is a finite filter of the i.i.d. phase increments (variance sigma2_ph). Returns, per order
%   (column), the two-sided PSD per Hz at the temporal frequencies nu and the autocovariance c(d),
%   d = 0..N (c(0) = E{b_{l,p}^2}).

    N_CD = size(basis, 1);
    N = N_CD - 1;
    psd = zeros(numel(nu), numel(orders));
    autocovariance = zeros(N + 1, numel(orders));
    for i = 1:numel(orders)
        increment_filter = cumsum(basis(:, orders(i) + 1)/sqrt(N_CD));   % the last entry is 0 for p >= 1
        two_sided = xcorr(increment_filter(1:end-1), N);                % sum_j h_j h_{j+d}, d = -N..N
        autocovariance(:, i) = sigma2_ph*two_sided(N+1:end);
        psd(:, i) = eepn.theory.psd_from_autocovariance(autocovariance(:, i), nu, T_sym);
    end
end
