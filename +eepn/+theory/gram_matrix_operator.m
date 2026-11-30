function apply_A = gram_matrix_operator(scheme, N, P)
%GRAM_MATRIX_OPERATOR Matrix-free product x -> A*x with the Gram matrix of eepn.theory.gram_matrix.
%   apply_A = eepn.theory.gram_matrix_operator(scheme, N)
%   apply_A = eepn.theory.gram_matrix_operator('order', N, P)
%   returns a function handle for the same A = H'*H/N_CD as eepn.theory.gram_matrix, without
%   forming the N x N matrix. Use it for the leading eigenvalues at the real N (several thousand).

    % (D*x)_i = sum_{j >= i} x_j and (D'*y)_j = sum_{i <= j} y_i for D = triu(ones(N+1, N)).
    increments_to_phases = @(x) [flip(cumsum(flip(x))); 0];
    phases_to_increments = @(y) cumsum(y(1:end-1));

    switch scheme
        case 'LO'
            M = N/2;
            upper_ones_times = @(x) flip(cumsum(flip(x)));
            upper_ones_transposed_times = @(y) cumsum(y);
            apply_A = @(x) [upper_ones_transposed_times(upper_ones_times(x(1:M))); ...
                            upper_ones_times(upper_ones_transposed_times(x(M+1:end)))]/(N + 1);
            return
        case 'CPR'
            P = 0;
        case 'TR'
            P = 1;
        case 'order'
            % P as given by the caller
        otherwise
            error('eepn:theory:unknownScheme', 'Unknown scheme "%s".', scheme);
    end

    basis = eepn.theory.orthonormal_polynomial_basis(N + 1, P);
    remove_fit = @(phases) phases - basis*(basis.'*phases);
    apply_A = @(x) phases_to_increments(remove_fit(increments_to_phases(x)))/(N + 1);
end
