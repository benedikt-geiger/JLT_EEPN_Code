function components = estimate_fdpe_components_xcorr(Rx_symbols, reference_symbols, order0_phase, cfg, P)
%ESTIMATE_FDPE_COMPONENTS_XCORR Data-aided (or decision-directed) estimate of the FDPE components 1..P.
%   components = estimate_fdpe_components_xcorr(Rx_symbols, reference_symbols, order0_phase, cfg, P)
%   returns an N x (P+1) matrix: column 1 is order0_phase (the CPR estimate of the mean phase),
%   columns 2..P+1 the estimated components of order 1..P (paper Sec. VII-B, system identification):
%     1. derotate the received symbols by order0_phase,
%     2. per estimation window of cfg.full_compensation_estimation_window symbols (N_est), started
%        every cfg.full_compensation_estimation_hop symbols: cross-correlation with the reference
%        symbols (transmitted symbols or decisions), kept for |q| <= cfg.full_compensation_akf_length (Q),
%     3. phase of its DFT on the 2Q+1 frequencies f = v*R_sym/(2Q+1), v = -Q..Q, least-squares
%        projection onto psi_1..psi_P (eepn.theory.orthonormal_polynomial_basis at these frequencies),
%     4. linear interpolation between the window centers (held constant outside),
%     5. optional ideal low-pass on the components (cfg.full_compensation_cutoff_hz, lowpass_fdpe_components.m).
%   Used by the 'components' realization of full_compensation.m.

    N = numel(Rx_symbols);
    Rx_symbols = Rx_symbols(:);
    reference_symbols = reference_symbols(:);
    order0_phase = order0_phase(:);
    Q = cfg.full_compensation_akf_length;
    N_est = cfg.full_compensation_estimation_window;
    hop = cfg.full_compensation_estimation_hop;

    starts = (1:hop:N-N_est+1).';
    centers = starts + (N_est-1)/2;
    N_CD = cfg.CD_memory + 1;
    % The DFT of the 2Q+1 lags lies at u = f/R_sym = v/(2Q+1), v = -Q..Q; the basis argument x = 1 is the
    % window end k = M, i.e. u = M/N_CD, hence x = u*N_CD/M.
    u = (-Q:Q).'/(2*Q+1);
    basis = sqrt(N_CD)*eepn.theory.orthonormal_polynomial_basis(N_CD, P, u*N_CD/((N_CD-1)/2));
    window_components = zeros(numel(starts), P);
    derotated = Rx_symbols.*exp(-1j*order0_phase);
    for first = 1:128:numel(starts)
        which = first:min(first+127, numel(starts));
        phase = eepn.rx.fdpe_phase_estimate(derotated, reference_symbols, starts(which), N_est, Q);
        beta = basis\phase;
        window_components(which, :) = beta(2:end, :).';
    end
    positions = min(max((1:N).', centers(1)), centers(end));
    components = [order0_phase, interp1(centers, window_components, positions, 'linear')];
    components = lowpass_fdpe_components(components, cfg);
end
