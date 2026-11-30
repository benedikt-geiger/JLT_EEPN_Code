function [weight_power, total_power] = isi_weight_power(sigma2_ph, N_CD, schemes, q_max, num_windows, batch_size)
%ISI_WEIGHT_POWER Monte Carlo mean power of the ISI weights Theta_l(q) of the EEPN-induced error.
%   [weight_power, total_power] = eepn.sim.isi_weight_power(sigma2_ph, N_CD, schemes, q_max, num_windows, batch_size)
%   draws num_windows independent CD windows of a Wiener LO phase (increment variance sigma2_ph,
%   global random stream, batches of batch_size windows), forms the residual phase of each scheme
%   on the window (LO-PC: FDPE theta^FDPE_l(f_k) = phi_{l-k} - phi_l; order P: least-squares fit of
%   order P removed, eepn.theory.residual_phase) and its weights
%   Theta_l(q) = (1/N_CD) sum_k theta^res_l(f_k) exp(j 2 pi k q/N_CD), q = 0..q_max (e_l = j sum_q x_{l-q} Theta_l(q)).
%   weight_power  [(q_max+1) x scheme] E{|Theta_l(q)|^2}/(sigma2_ph*N_CD) = .../(2 pi Delta_nu tau_CD)
%   total_power   [1 x scheme] E{sigma2_EEPN,l}/(sigma2_ph*N_CD) = sum over all q (Parseval)

    M = (N_CD - 1)/2;
    k = (-M:M).';
    fourier = exp(1j*2*pi*k*(0:q_max)/N_CD)/N_CD;   % N_CD x (q_max+1)
    orders = cellfun(@eepn.theory.compensation_order, schemes);
    basis = eepn.theory.orthonormal_polynomial_basis(N_CD, max([orders(~isnan(orders)), 0]));

    weight_power = zeros(q_max + 1, numel(schemes));
    total_power = zeros(1, numel(schemes));
    for b = 1:num_windows/batch_size
        increments = sqrt(sigma2_ph)*randn(N_CD - 1, batch_size);
        phase = [zeros(1, batch_size); cumsum(increments, 1)];   % phi at the window positions
        phase = phase - phase(M+1, :);                           % FDPE after LO-PC: subtract phi_l at the centre
        fdpe = flipud(phase);                                    % row k+M+1 <-> phi_{l-k}
        for s = 1:numel(schemes)
            residual = eepn.theory.residual_phase(fdpe, zeros(1, batch_size), orders(s), basis);
            weights = fourier.'*residual;                         % (q_max+1) x batch
            weight_power(:, s) = weight_power(:, s) + sum(abs(weights).^2, 2);
            total_power(s) = total_power(s) + sum(mean(residual.^2, 1));
        end
    end
    weight_power = weight_power/num_windows/(sigma2_ph*N_CD);
    total_power = total_power/num_windows/(sigma2_ph*N_CD);
end
