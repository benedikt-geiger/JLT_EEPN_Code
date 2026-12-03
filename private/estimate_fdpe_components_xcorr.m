function components = estimate_fdpe_components_xcorr(Rx_symbols, reference_symbols, order0_phase, cfg, P)
%ESTIMATE_FDPE_COMPONENTS_XCORR Data-aided (or decision-directed) estimate of the FDPE components 1..P.
%   components = estimate_fdpe_components_xcorr(Rx_symbols, reference_symbols, order0_phase, cfg, P)
%   returns an N x (P+1) matrix: column 1 is order0_phase (the CPR estimate of the mean phase),
%   columns 2..P+1 the estimated components of order 1..P (paper Sec. IX-A, system identification):
%     1. derotate the received symbols by order0_phase,
%     2. per estimation window of cfg.full_compensation_estimation_window symbols (N_est), started
%        every cfg.full_compensation_estimation_hop symbols: cross-correlation with the reference
%        symbols (transmitted symbols or decisions), kept for |q| <= cfg.full_compensation_akf_length (Q),
%     3. phase of its DFT on 2Q+1 frequencies, least-squares projection onto psi_1..psi_P
%        (eepn.theory.orthonormal_polynomial_basis at the 2Q+1 frequencies),
%     4. linear interpolation between the window centers (held constant outside),
%     5. optional ideal low-pass on the components (cfg.full_compensation_cutoff_hz, default Inf).
%   Used by the 'components' realization of full_compensation.m.

    N = numel(Rx_symbols);
    Rx_symbols = Rx_symbols(:);
    reference_symbols = reference_symbols(:);
    order0_phase = order0_phase(:);
    Q = cfg.full_compensation_akf_length;
    N_est = cfg.full_compensation_estimation_window;
    hop = cfg.full_compensation_estimation_hop;
    cutoff = Inf;
    if isfield(cfg, 'full_compensation_cutoff_hz')
        cutoff = cfg.full_compensation_cutoff_hz;
    end

    starts = (1:hop:N-N_est+1).';
    centers = starts + (N_est-1)/2;
    N_CD = cfg.CD_memory + 1;
    basis = sqrt(N_CD)*eepn.theory.orthonormal_polynomial_basis(N_CD, P, linspace(-1, 1, 2*Q+1).');
    window_components = zeros(numel(starts), P);
    derotated = Rx_symbols.*exp(-1j*order0_phase);
    fft_length = 2^nextpow2(2*N_est-1);
    for first = 1:128:numel(starts)
        which = first:min(first+127, numel(starts));
        indices = (0:N_est-1).' + starts(which).';
        cross_spectrum = fft(derotated(indices), fft_length, 1).*conj(fft(reference_symbols(indices), fft_length, 1));
        correlation = ifft(cross_spectrum, [], 1);
        correlation = correlation([fft_length-Q+1:fft_length, 1:Q+1], :);   % lags -Q..Q
        phase = fftshift(angle(fft(ifftshift(correlation, 1), [], 1)), 1);
        beta = basis\phase;
        window_components(which, :) = beta(2:end, :).';
    end
    positions = min(max((1:N).', centers(1)), centers(end));
    components = [order0_phase, interp1(centers, window_components, positions, 'linear')];

    if isfinite(cutoff)
        frequency = (-floor(N/2):ceil(N/2)-1).'*cfg.symbol_rate/N;
        spectrum = fftshift(fft(components(:, 2:end)), 1);
        spectrum(abs(frequency) > cutoff, :) = 0;
        components(:, 2:end) = real(ifft(ifftshift(spectrum, 1)));
    end
end
