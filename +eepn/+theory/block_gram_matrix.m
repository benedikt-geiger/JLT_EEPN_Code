function A_block = block_gram_matrix(A, B)
%BLOCK_GRAM_MATRIX Gram matrix Abar(B) of the block-averaged EEPN distortion power.
%   A_block = eepn.theory.block_gram_matrix(A, B) returns
%   Abar(B) = (1/B) * sum_{r=0}^{B-1} S_r'*A*S_r (paper Sec. VII) for the N x N Gram matrix A.
%   Abar(B) acts on the N+B-1 increments that cover a block of B symbols; S_r selects the N
%   increments of the window at offset r.

    N = size(A, 1);
    A_block = zeros(N + B - 1);
    for r = 0:B-1
        window = r+1:r+N;
        A_block(window, window) = A_block(window, window) + A;
    end
    A_block = A_block/B;
end
