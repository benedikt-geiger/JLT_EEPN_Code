function coefficients = estimate_blind_full_compensation_coefficients(Rx_symbols_CPR0, order, half, cfg)
%ESTIMATE_BLIND_FULL_COMPENSATION_COEFFICIENTS Block-wise blind order-m
%FDPE coefficient estimate via a parametric constellation-distance
%gradient descent.
%   Rx_symbols_CPR0 is the symbol-rate receive signal with the local
%   order-0 (constant) phase term already removed (e.g. by CPR with
%   cfg.CPR_mode = 'blind'). order is the polynomial order m. half is the
%   half-width, in symbols, of the CD-memory window (see
%   calculate_EEPN_distortion_power_full_compensation). No Tx_symbols are
%   used anywhere in this file.
%
%   This generalizes blind_phase_search.m's constellation-distance
%   criterion (a discrete search over one parameter, order 0) to a
%   continuous Gauss-Newton optimization over the order coefficients
%   a = [a_1..a_order] directly -- the same guiding principle as CMA/MMA
%   (minimize a blind, constellation-structure-based distortion measure),
%   but applied to this codebase's own order-m all-pass parametrization
%   instead of a general unconstrained FIR equalizer, so the result plugs
%   directly into apply_block_fdpe_filter like every other estimator
%   here.
%
%   For one cfg.compensation_block_length-symbol block with a0-corrected
%   samples Rx0, the compensated block is
%       y(a) = conv(Rx0, comp_filter(a), 'same'),
%       comp_filter(a) = fftshift(ifft(ifftshift(exp(-1j*theta(a))))),
%       theta(a) = sum_{p=1}^{order} a_p * M_p,   M_p = flip((n*scale).^p),
%   with n, scale and taps = cfg.compensation_filter_taps exactly as in
%   apply_block_fdpe_filter, so a's meaning matches what that function
%   will later do with it. The Gauss-Newton solve below is done in the
%   normalized coefficients a' = a.*half.^(1:order)' (equivalently, using
%   M'_p = flip((n/taps).^p) in place of M_p): for order above a couple,
%   the raw M is a catastrophically ill-conditioned monomial basis (n*
%   scale reaches +/-half, i.e. terms up to half^order) -- the exact same
%   ill-conditioning already hit (and fixed the same way) in windowed_
%   polynomial_fit.m and estimate_data_aided_full_compensation_
%   coefficients.m. Without this, Gauss-Newton on the raw basis simply
%   fails to converge for order above ~2-3 (empirically verified: all
%   a_p come out uncorrelated with the true values, ~0, at order 10).
%   The cost is the same one blind_phase_search.m and CMA/MMA-family
%   algorithms use: distance to the nearest constellation point,
%       C(a) = sum_l |y_l(a) - nearest_point(y_l(a))|^2,
%   with the nearest-point decision treated as locally constant for the
%   gradient (standard in decision-directed LMS/CMA/MMA derivations).
%   Since theta(a') is linear in a', the Jacobian J_p = dy/da'_p =
%   conv(Rx0, ifft(-1j*M'_p.*exp(-1j*theta(a'))) [with the same fftshift/
%   ifftshift as comp_filter], 'same') is exact (no finite differences),
%   and each block runs cfg.full_compensation_blind_gn_iterations
%   Levenberg-Marquardt-damped Gauss-Newton steps on a'
%   (cfg.full_compensation_blind_lm_damping sets the relative damping),
%   warm-started from the previous block's converged a' (a' = 0 for the
%   first block, i.e. no genie/data-derived initial guess). a' is
%   converted back to raw a_p = a'_p/half^p only when writing the output.
%
%   coefficients is an order-by-N matrix (rows p = 1..order), matching
%   the convention consumed by apply_block_fdpe_filter, piecewise
%   constant over each block.

    Rx_symbols_CPR0 = Rx_symbols_CPR0(:);
    N = length(Rx_symbols_CPR0);

    taps = cfg.compensation_filter_taps;
    block_length = cfg.compensation_block_length;
    overlap = round(cfg.compensation_block_overlap*block_length);
    hop = block_length - overlap;
    num_iter = cfg.full_compensation_blind_gn_iterations;
    lm_damping = cfg.full_compensation_blind_lm_damping;

    n = (-taps:taps).';
    x_tap = n/taps;
    M = flip(x_tap.^(1:order), 1);   % (2*taps+1)-by-order, column p = flip((n/taps)^p), well-conditioned
    powers = (1:order).';

    constellation = qammod((0:cfg.mod_order-1).', cfg.mod_order, 'UnitAveragePower', true);

    starts = 1:hop:(N - block_length + 1);
    coefficients = zeros(order, N);
    a_norm = zeros(order, 1);   % warm-started across blocks; starts at 0 for the first block

    for iter = 1:numel(starts)
        start_idx = starts(iter);
        end_idx = start_idx + block_length - 1;
        Rx0 = Rx_symbols_CPR0(start_idx:end_idx);

        for gn = 1:num_iter
            theta = M*a_norm;
            base = exp(-1j*theta);
            comp_filter = fftshift(ifft(ifftshift(base)));
            y = conv(Rx0, comp_filter, 'same');

            distances_sq = abs(y - constellation.').^2;
            [~, idx_min] = min(distances_sq, [], 2);
            residual = y - constellation(idx_min);

            J = zeros(block_length, order);
            for p = 1:order
                dfilter = fftshift(ifft(ifftshift(-1j*M(:,p).*base)));
                J(:, p) = conv(Rx0, dfilter, 'same');
            end

            g = 2*real(J'*residual);
            H = 2*real(J'*J);
            damping = lm_damping*trace(H)/order;
            delta = -(H + damping*eye(order)) \ g;
            a_norm = a_norm + delta;
        end

        a = a_norm./(half.^powers);
        coefficients(:, start_idx:end_idx) = repmat(a, 1, end_idx-start_idx+1);
    end
end
