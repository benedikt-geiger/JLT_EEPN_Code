function Rx_symbols_comp = apply_fdpe_component_filter(Rx_symbols, components, cfg)
%APPLY_FDPE_COMPONENT_FILTER Compensate the FDPE given by its components of order 0..P (all-pass, Sec. V).
%   Rx_symbols_comp = apply_fdpe_component_filter(Rx_symbols, components, cfg)
%   components  N x (P+1) matrix, column p+1 = component of order p per symbol (column 1: mean phase)
%   The compensated phase is theta^comp_l(f) = sum_p components(l, p+1) psi_p(f). The value at the
%   band center, theta^comp_l(0), is removed by a derotation per symbol; the frequency-dependent
%   remainder theta^comp_l(f) - theta^comp_l(0) by a FIR all-pass with 2*cfg.compensation_filter_taps+1
%   taps, whose frequency response exp(-j(...)) is sampled at as many frequencies f = v*R_sym/(2*taps+1) as it has taps.
%   The filter is updated block-wise (cfg.compensation_block_length, cfg.compensation_block_overlap)
%   with the components at the block center. Samples outside the written blocks stay zero (they lie
%   in the discarded region). Used by the 'components' realization of full_compensation.m.

    P = size(components, 2) - 1;
    taps = cfg.compensation_filter_taps;
    block = cfg.compensation_block_length;
    hop = block - round(block*cfg.compensation_block_overlap);
    guard = floor((block - hop)/2);
    if guard < taps
        error('apply_fdpe_component_filter:Guard', ...
            'Block guard %d is shorter than the one-sided filter length %d.', guard, taps);
    end
    N_CD = cfg.CD_memory + 1;
    center_values = sqrt(N_CD)*eepn.theory.orthonormal_polynomial_basis(N_CD, P, 0);
    Rx_symbols = Rx_symbols(:).*exp(-1j*(components*center_values.'));
    Rx_symbols_comp = zeros(size(Rx_symbols));
    % The IFFT of the 2*taps+1 samples treats them as the DFT bins u = f/R_sym = v/(2*taps+1); the basis
    % argument x = 1 is the window end k = M, i.e. u = M/N_CD, hence x = u*N_CD/M.
    u = (-taps:taps).'/(2*taps+1);
    tap_values = sqrt(N_CD)*eepn.theory.orthonormal_polynomial_basis(N_CD, P, u*N_CD/((N_CD-1)/2));
    starts = 1:hop:numel(Rx_symbols)-block+1;
    fft_length = 2^nextpow2(block + 2*taps);
    for first_block = 1:256:numel(starts)
        which = first_block:min(first_block+255, numel(starts));
        first = starts(which);
        centers = round(first + (block-1)/2);
        theta = (tap_values(:, 2:end) - center_values(2:end))*components(centers, 2:end).';
        kernels = fftshift(ifft(ifftshift(exp(-1j*theta), 1), [], 1), 1);
        indices = (0:block-1).' + first;
        filtered = ifft(fft(Rx_symbols(indices), fft_length, 1).*fft(kernels, fft_length, 1), [], 1);
        write_indices = (guard:guard+hop-1).' + first;
        values = filtered(taps+guard+1:taps+guard+hop, :);
        Rx_symbols_comp(write_indices(:)) = values(:);
    end
end
