function phase = fdpe_phase_estimate(derotated_symbols, reference_symbols, window_starts, N_est, Q)
%FDPE_PHASE_ESTIMATE Estimated FDPE on 2Q+1 frequencies per estimation window (system identification).
%   phase = eepn.rx.fdpe_phase_estimate(derotated_symbols, reference_symbols, window_starts, N_est, Q)
%   derotated_symbols   received symbols derotated by the LO-PC estimate, y_s*exp(-1j*phi_s)
%   reference_symbols   transmitted symbols (data-aided) or decisions
%   window_starts       first symbol index of each estimation window (vector)
%   N_est               number of symbols per estimation window
%   Q                   number of one-sided correlation lags
%   phase(j, w)         arg of the DFT of the cross-correlation (lags -Q..Q) of window w at the frequency
%                       f = (j-Q-1)*R_sym/(2Q+1), i.e. the estimated FDPE theta^FDPE(f) (paper Sec. V-A, IX-A).
%   Used by full_compensation.m ('components' realization, via estimate_fdpe_components_xcorr) and by
%   Paper_Figures/export_phase_examples_for_paper.m.

    derotated_symbols = derotated_symbols(:);
    reference_symbols = reference_symbols(:);
    window_starts = window_starts(:).';
    fft_length = 2^nextpow2(2*N_est-1);
    indices = (0:N_est-1).' + window_starts;
    cross_spectrum = fft(derotated_symbols(indices), fft_length, 1).*conj(fft(reference_symbols(indices), fft_length, 1));
    correlation = ifft(cross_spectrum, [], 1);
    correlation = correlation([fft_length-Q+1:fft_length, 1:Q+1], :);   % lags -Q..Q
    phase = fftshift(angle(fft(ifftshift(correlation, 1), [], 1)), 1);
end
