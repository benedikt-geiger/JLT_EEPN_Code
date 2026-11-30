function lambda = drop_zero_eigenvalues(lambda)
%DROP_ZERO_EIGENVALUES Remove numerically zero or negative eigenvalues; return a column vector.
%   lambda = eepn.theory.drop_zero_eigenvalues(lambda)
%   Compensation of order P leaves A with rank N-P. eig returns the remaining eigenvalues as
%   rounding noise around zero, partly negative; they carry no power but break log(1 - 2j*lambda*t)
%   and Monte Carlo samples of sum(lambda_i*chi2_1).

    lambda = lambda(:);
    lambda = lambda(lambda > 1e-10*max(lambda));
end
