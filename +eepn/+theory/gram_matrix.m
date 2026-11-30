function A = gram_matrix(scheme, N, P)
%GRAM_MATRIX Gram matrix A of the EEPN distortion power for one compensation scheme.
%   A = eepn.theory.gram_matrix(scheme, N)
%   A = eepn.theory.gram_matrix('order', N, P)
%   returns the N x N matrix A = H'*H/N_CD with sigma2_EEPN = Delta_phi'*A*Delta_phi, where
%   Delta_phi holds the N phase increments of the CD window and H is the residual map of the
%   scheme (paper Sec. VI). N is the paper N = cfg.CD_memory; the window has N_CD = N + 1 samples.
%
%   scheme  'LO'     LO phase cancellation
%           'CPR'    compensation of order P = 0
%           'TR'     timing recovery, compensation of order P = 1
%           'order'  compensation of order P (least-squares polynomial fit of degree P)

    switch scheme
        case 'LO'
            residual_map = lo_phase_cancellation_residual_map(N);
        case 'CPR'
            residual_map = polynomial_fit_residual_map(N, 0);
        case 'TR'
            residual_map = polynomial_fit_residual_map(N, 1);
        case 'order'
            residual_map = polynomial_fit_residual_map(N, P);
        otherwise
            error('eepn:theory:unknownScheme', 'Unknown scheme "%s".', scheme);
    end
    A = (residual_map.'*residual_map)/(N + 1);
end

function H = lo_phase_cancellation_residual_map(N)
% LO phase cancellation removes the phase at the window centre, so the residual phase at offset k
% is the sum of the increments between the centre and k (paper App. D).
    M = N/2;
    upper_ones = triu(ones(M));
    H = [upper_ones, zeros(M); zeros(1, N); zeros(M), -upper_ones.'];
end

function H = polynomial_fit_residual_map(N, P)
% Residual of the least-squares polynomial fit of degree P to the phase samples. The phases are
% cumulative sums of the increments; their common offset is removed by the fit for every P >= 0.
    increment_to_phase = triu(ones(N+1, N));
    basis = eepn.theory.orthonormal_polynomial_basis(N + 1, P);
    H = increment_to_phase - basis*(basis.'*increment_to_phase);
end
