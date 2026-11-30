function lambda = leading_eigenvalues(apply_A, N, k)
%LEADING_EIGENVALUES The k largest eigenvalues (descending) of a symmetric PSD operator on R^N.
%   lambda = eepn.theory.leading_eigenvalues(apply_A, N, k) with apply_A from
%   eepn.theory.gram_matrix_operator.

    % A few more than k are requested so that eigenvalue pairs (LO-PC) at the cut are complete.
    num_requested = k + 4;

    if N <= 4*num_requested
        A = zeros(N);
        for j = 1:N
            unit_vector = zeros(N, 1);
            unit_vector(j) = 1;
            A(:, j) = apply_A(unit_vector);
        end
        lambda_all = sort(eig((A + A.')/2), 'descend');
    else
        options.issym = true;
        options.isreal = true;
        options.tol = 1e-13;
        options.maxit = 5000;
        options.p = min(N, max(4*num_requested, 150));
        lambda_all = sort(eigs(apply_A, N, num_requested, 'largestreal', options), 'descend');
    end
    lambda = lambda_all(1:k);
end
