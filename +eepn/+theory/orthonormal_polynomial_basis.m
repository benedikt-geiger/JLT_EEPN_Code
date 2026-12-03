function basis = orthonormal_polynomial_basis(N_CD, P, x)
%ORTHONORMAL_POLYNOMIAL_BASIS Unit-norm sampled polynomials psi_p, p = 0..P, on the CD window.
%   basis = eepn.theory.orthonormal_polynomial_basis(N_CD, P) returns the N_CD x (P+1) matrix
%   whose column p+1 is the unit-norm vector psi_p of the paper (Sec. III and VI), sampled at the
%   N_CD window offsets k = -M..M, M = (N_CD-1)/2, with positive leading coefficient.
%   N_CD is the number of phase samples in the CD window (cfg.CD_memory + 1, odd).
%   basis = eepn.theory.orthonormal_polynomial_basis(N_CD, P, x) evaluates the same polynomials
%   (same scale as the unit-norm columns) at arbitrary points x, where x = -1 and x = 1 are the
%   window ends k = -M and k = M; e.g. at the frequencies of a filter or of an estimator.

    if mod(N_CD, 2) ~= 1
        error('eepn:theory:evenWindow', 'N_CD must be odd (got %d).', N_CD);
    end

    M = (N_CD - 1)/2;
    t = (-M:M).'/M;

    % Legendre polynomials instead of monomials keep the QR well conditioned for large P.
    legendre = local_legendre(t, P);
    [basis, R] = qr(legendre, 0);
    % qr leaves the sign of each column open; the paper fixes a positive leading coefficient.
    column_signs = sign(sum(basis.*legendre, 1));
    if nargin < 3
        basis = basis.*column_signs;
        return
    end
    % basis = legendre*inv(R) on the grid, so the polynomials at other points follow from inv(R).
    basis = local_legendre(x(:), P)*(R\diag(column_signs));
end

function legendre = local_legendre(t, P)
    legendre = zeros(numel(t), P+1);
    legendre(:, 1) = 1;
    if P >= 1
        legendre(:, 2) = t;
    end
    for p = 2:P
        legendre(:, p+1) = ((2*p-1)*t.*legendre(:, p) - (p-1)*legendre(:, p-1))/p;
    end
end
