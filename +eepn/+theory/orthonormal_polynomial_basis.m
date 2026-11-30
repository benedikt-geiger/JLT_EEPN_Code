function basis = orthonormal_polynomial_basis(N_CD, P)
%ORTHONORMAL_POLYNOMIAL_BASIS Unit-norm sampled polynomials psi_p, p = 0..P, on the CD window.
%   basis = eepn.theory.orthonormal_polynomial_basis(N_CD, P) returns the N_CD x (P+1) matrix
%   whose column p+1 is the unit-norm vector psi_p of the paper (Sec. III and VI), sampled at the
%   N_CD window offsets k = -M..M, M = (N_CD-1)/2, with positive leading coefficient.
%   N_CD is the number of phase samples in the CD window (cfg.CD_memory + 1, odd).

    if mod(N_CD, 2) ~= 1
        error('eepn:theory:evenWindow', 'N_CD must be odd (got %d).', N_CD);
    end

    M = (N_CD - 1)/2;
    t = (-M:M).'/M;

    % Legendre polynomials instead of monomials keep the QR well conditioned for large P.
    legendre = zeros(N_CD, P+1);
    legendre(:, 1) = 1;
    if P >= 1
        legendre(:, 2) = t;
    end
    for p = 2:P
        legendre(:, p+1) = ((2*p-1)*t.*legendre(:, p) - (p-1)*legendre(:, p-1))/p;
    end

    [basis, ~] = qr(legendre, 0);
    % qr leaves the sign of each column open; the paper fixes a positive leading coefficient.
    basis = basis.*sign(sum(basis.*legendre, 1));
end
