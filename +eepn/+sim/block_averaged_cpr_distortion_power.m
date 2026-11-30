function block_average = block_averaged_cpr_distortion_power(sigma2_ph, N_CD, B)
%BLOCK_AVERAGED_CPR_DISTORTION_POWER Block-averaged EEPN distortion power after CPR on one LO phase path.
%   block_average = eepn.sim.block_averaged_cpr_distortion_power(sigma2_ph, N_CD, B) draws a Wiener
%   phase at the symbol rate (increment variance sigma2_ph, global random stream) that covers the
%   CD windows of one block of B symbols (B + N_CD - 1 samples), computes the EEPN distortion power
%   after CPR of every symbol, i.e. the variance of the phase over its N_CD-sample window
%   (as calculate_EEPN_distortion_power_CPR), and returns its block average sigma2bar_EEPN,l(B).

    num_samples = B + N_CD - 1;
    phase = cumsum(sqrt(sigma2_ph)*randn(num_samples, 1));
    % Window sums from cumulative sums: O(num_samples) instead of O(num_samples*N_CD).
    cumulative_phase = cumsum([0; phase]);
    cumulative_phase_squared = cumsum([0; phase.^2]);
    window_sum = cumulative_phase(N_CD+1:end) - cumulative_phase(1:end-N_CD);
    window_sum_of_squares = cumulative_phase_squared(N_CD+1:end) - cumulative_phase_squared(1:end-N_CD);
    distortion_power = window_sum_of_squares/N_CD - (window_sum/N_CD).^2;
    block_average = mean(distortion_power);
end
