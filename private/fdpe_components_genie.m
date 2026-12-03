function components = fdpe_components_genie(Rx_phi, cfg, P)
%FDPE_COMPONENTS_GENIE Genie-aided FDPE components of order 0..P from the known LO phase.
%   components = fdpe_components_genie(Rx_phi, cfg, P) returns an N x (P+1) matrix; column p+1 is
%   the projection of the LO phase over the CD window (N_CD = cfg.CD_memory+1 symbols, centered
%   at symbol l) onto psi_p (eepn.theory.orthonormal_polynomial_basis, scaled to mean square one),
%   i.e. the paper's b_{l,p} up to the sign convention of the window direction; column 1 is the
%   window mean of the phase. The phase is
%   Rx_phi downsampled by cfg.oversampling_factor; at the ends it is continued by its first and
%   last value. Used by the 'components' realization of full_compensation.m ('phase_based').

    phi = Rx_phi(1:cfg.oversampling_factor:end);
    phi = phi(:);
    N_CD = cfg.CD_memory + 1;
    half = (N_CD - 1)/2;
    basis = sqrt(N_CD)*eepn.theory.orthonormal_polynomial_basis(N_CD, P);
    padded = [repmat(phi(1), half, 1); phi; repmat(phi(end), half, 1)];
    components = zeros(numel(phi), P+1);
    for p = 0:P
        filtered = fftfilt(flip(basis(:, p+1))/N_CD, padded);
        components(:, p+1) = (-1)^p*filtered(N_CD:end);
    end
end
