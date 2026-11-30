function J = data_induced_acf(sigma2_ph, N_CD, schemes, lags, num_windows, batch_size)
%DATA_INDUCED_ACF Monte Carlo ACF J(dl) of the data-induced fluctuation of the instantaneous EEPN error power.
%   J = eepn.sim.data_induced_acf(sigma2_ph, N_CD, schemes, lags, num_windows, batch_size) evaluates,
%   for Gaussian symbols (kappa = 2),
%     J(dl) = E{|(1/N_CD) sum_k theta1(f_k) theta2(f_k) exp(-j 2 pi k dl/N_CD)|^2}
%   with the residual phases theta1, theta2 of the CD windows at l and l + dl (eepn.theory.residual_phase:
%   LO-PC subtracts phi_l, order P the least-squares fit), averaged over num_windows windows of a
%   Wiener LO phase (increment variance sigma2_ph, global random stream; windows half a window apart,
%   batches of batch_size). Returns [lag x scheme].

    M = (N_CD - 1)/2;
    k = (-M:M).';
    orders = cellfun(@eepn.theory.compensation_order, schemes);
    basis = eepn.theory.orthonormal_polynomial_basis(N_CD, max([orders(~isnan(orders)), 0]));
    num_batches = ceil(num_windows/batch_size);

    J = zeros(numel(lags), numel(schemes));
    for b = 1:num_batches
        centers = N_CD + (0:batch_size-1)*M;                      % window centres l, half a window apart
        phase = cumsum(sqrt(sigma2_ph)*randn(centers(end) + 2*N_CD, 1));
        window_1 = phase(centers - k);                            % N_CD x batch, row k+M+1 <-> phi_{l-k}
        residual_1 = cell(numel(schemes), 1);
        for s = 1:numel(schemes)
            residual_1{s} = eepn.theory.residual_phase(window_1, phase(centers).', orders(s), basis);
        end
        for i = 1:numel(lags)
            dl = lags(i);
            window_2 = phase(centers + dl - k);
            dft_row = exp(-1j*2*pi*k*dl/N_CD).'/N_CD;
            for s = 1:numel(schemes)
                residual_2 = eepn.theory.residual_phase(window_2, phase(centers + dl).', orders(s), basis);
                J(i, s) = J(i, s) + sum(abs(dft_row*(residual_1{s}.*residual_2)).^2);
            end
        end
    end
    J = J/(num_batches*batch_size);
end
