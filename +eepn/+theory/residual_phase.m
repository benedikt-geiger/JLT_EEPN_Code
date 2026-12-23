function residual = residual_phase(window_phases, center_phase, P, basis)
%RESIDUAL_PHASE Residual phase on the CD window after LO phase cancellation or compensation of order P.
%   residual = eepn.theory.residual_phase(window_phases, center_phase, P, basis)
%   window_phases  N_CD x W LO phase samples of W windows (row k+M+1 <-> phi_{l-k})
%   center_phase   1 x W phase phi_l at the window centres
%   P              compensation order; NaN selects LO phase cancellation
%   basis          N_CD x (P_max+1) from eepn.theory.orthonormal_polynomial_basis, P <= P_max
%   LO phase cancellation subtracts phi_l; compensation of order P subtracts the least-squares
%   polynomial fit of degree P (paper Sec. VI-B).

    if isnan(P)
        residual = window_phases - center_phase;
        return
    end
    fit_basis = basis(:, 1:P+1);
    residual = window_phases - fit_basis*(fit_basis.'*window_phases);
end
