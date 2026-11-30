function lambda = block_eigenvalues(A_coarse, K, B_coarse)
%BLOCK_EIGENVALUES Eigenvalues of the block Gram matrix Abar(B) from the coarse grid (paper Sec. VII-B).
%   lambda = eepn.theory.block_eigenvalues(A_coarse, K, B_coarse) returns K times the nonzero
%   eigenvalues of Abar'(B') = eepn.theory.block_gram_matrix(A_coarse, B_coarse) as a column vector,
%   unscaled by sigma_ph^2. A_coarse is the Gram matrix A' on the coarse grid with N'_CD samples,
%   K = N_CD/N'_CD the spectral scale factor, and B_coarse = B' the block length on the coarse grid.

    lambda = eepn.theory.drop_zero_eigenvalues(K*eig(eepn.theory.block_gram_matrix(A_coarse, B_coarse)));
end
