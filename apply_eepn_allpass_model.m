function [Rx_symbols_model, info] = apply_eepn_allpass_model(Tx_symbols, Rx_phi, cfg, opts)
%APPLY_EEPN_ALLPASS_MODEL Direct-phase all-pass model of the EEPN system,
%including the LO phase cancellation (LO-PC).
%   The EEPN system after the CDC filter is modeled as a time-varying
%   all-pass filter (ECOC26, Eq. 1-2)
%
%       H_t(f) = exp(j*theta_t(f)),   theta_t(f) = phi_{t - tau_gr(f)} - phi_t,
%
%   where the "- phi_t" term is the LO-PC. In contrast to the compensation
%   filters (private/apply_block_fdpe_filter.m), which insert a polynomial
%   approximation a0 + a1*f + ... of this phase, the true LO phase walk-off
%   is inserted directly here. Symbol-rate input, ideal Nyquist pulse
%   shaping/matched filtering (no ISI, no noise) is assumed, i.e. the
%   model acts on Tx_symbols and its output is comparable to
%   LO_phase_cancellation(Rx_symbols, Rx_phi, cfg).
%
%   Tx_symbols are the transmitted symbols, Rx_phi the real, unwrapped LO
%   phase at the oversampled rate (both as returned by
%   generate_received_symbols). The realization mirrors
%   apply_block_fdpe_filter: an FIR filter with 2*taps+1 coefficients is
%   built from exp(j*theta) on a frequency grid of 2*taps+1 bins (bin n
%   corresponds to the LO-phase offset n*scale symbols, scale =
%   half/taps, half = ceil(cfg.CD_memory/2)), assumed constant over one
%   block of cfg.compensation_block_length symbols, and applied by
%   overlap-add with overlap cfg.compensation_block_overlap. Uses
%   cfg.compensation_filter_taps, cfg.compensation_block_length,
%   cfg.compensation_block_overlap, cfg.CD_memory, cfg.oversampling_factor,
%   cfg.symbol_rate.
%
%   Frequency bin n observes the LO phase at offset -n*scale from the
%   block center: this is the sign convention implied by apply_block_fdpe_
%   filter (it flips the polynomial phase ramp and applies exp(-j*ramp),
%   i.e. it inverts exactly this system). opts.offset_sign (default -1)
%   selects the sign in phi_sym(center + offset_sign*n*scale) and exists
%   only to verify this convention numerically.
%
%   opts.backend selects the convolution: 'block' (default, unchanged
%   original: conv(...,'same') per block) or 'fft' (overlap-save with
%   batched FFTs, computes only the kept samples; much faster for long
%   filters/large N_CD). Both share the same block schedule and agree to
%   floating-point precision whenever taps <= guard = floor(overlap/2)
%   (see experiments/test_allpass_backend_equivalence.m); for taps > guard
%   the 'block' backend truncates the filter at the block edges and the
%   backends differ by design. opts.chunk_elements (default 4e6) bounds
%   the matrix size per FFT chunk of the 'fft' backend.
%
%   Rx_symbols_model is a column vector. Samples before the first block,
%   in its guard region and past the last full block are left at zero;
%   these must be excluded from every analysis, as for the compensation
%   filters (cfg.discard_symbols_analysis >= cfg.compensation_block_length
%   is sufficient).
%
%   info collects the numerical realization: taps, scale, half_window,
%   hop, and nu_grid = taps/T_cd, the Nyquist frequency (Hz) of the LO
%   phase-noise components that the frequency grid can represent.

    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts, 'offset_sign')
        opts.offset_sign = -1;
    end
    if ~isfield(opts, 'backend')
        opts.backend = 'block';
    end
    if ~isfield(opts, 'chunk_elements')
        opts.chunk_elements = 4e6;
    end
    if ~any(strcmp(opts.backend, {'block', 'fft'}))
        error('apply_eepn_allpass_model:UnknownBackend', 'Unknown opts.backend "%s".', opts.backend);
    end

    x = Tx_symbols(:);
    N = length(x);
    phi = Rx_phi(1:cfg.oversampling_factor:end);
    phi = phi(:);
    if length(phi) ~= N
        error('apply_eepn_allpass_model:LengthMismatch', ...
            'Tx_symbols (%d) and the symbol-rate LO phase (%d) must have the same length.', N, length(phi));
    end

    taps = cfg.compensation_filter_taps;
    block_length = cfg.compensation_block_length;
    overlap = round(cfg.compensation_block_overlap * block_length);
    hop = block_length - overlap;
    guard = floor(overlap/2);

    half = ceil(cfg.CD_memory/2);
    scale = half/taps;
    n = (-taps:taps).';

    schedule = block_schedule(N, block_length, cfg.compensation_block_overlap);
    if strcmp(opts.backend, 'fft')
        Rx_symbols_model = allpass_fft_backend(x, phi, schedule, taps, scale, opts);
        num_blocks = 0;    % nothing left for the block loop below
    else
        Rx_symbols_model = zeros(N, 1);
        num_blocks = numel(schedule.start);
    end
    for iter = 1:num_blocks
        start_idx = schedule.start(iter);
        end_idx = start_idx + block_length - 1;
        center_idx = schedule.center(iter);
        write_start = schedule.write_start(iter);
        write_end = schedule.write_end(iter);

        % LO phase at the (fractional) offsets seen by the frequency bins,
        % linearly interpolated between symbol-rate samples; clamped at the
        % sequence edges (those samples fall inside the discarded region).
        position = min(max(center_idx + opts.offset_sign*n*scale, 1), N);
        lower_idx = min(floor(position), N - 1);
        weight = position - lower_idx;
        phi_at_offset = (1 - weight).*phi(lower_idx) + weight.*phi(lower_idx + 1);

        theta = phi_at_offset - phi(center_idx);
        allpass_filter = fftshift(ifft(ifftshift(exp(1j*theta))));
        block_out = conv(x(start_idx:end_idx), allpass_filter, 'same');
        Rx_symbols_model(write_start:write_end) = block_out((guard+1):(guard+hop));
    end

    if nargout > 1
        info.taps = taps;
        info.scale = scale;
        info.half_window = half;
        info.hop = hop;
        info.nu_grid = taps*cfg.symbol_rate/cfg.CD_memory;
        info.backend = opts.backend;
    end
end

function schedule = block_schedule(N, block_length, overlap_ratio)
%BLOCK_SCHEDULE Block starts, centers and written sample ranges, shared by
%both backends (identical to the scheduling of private/apply_block_fdpe_
%filter.m). Blocks whose written range would exceed N are dropped.
    overlap = round(overlap_ratio*block_length);
    hop = block_length - overlap;
    guard = floor(overlap/2);
    start = 1:hop:(N - block_length + 1);
    write_start = start + guard;
    write_end = write_start + hop - 1;
    keep = write_end <= N;
    schedule.start = start(keep);
    schedule.center = round((schedule.start + schedule.start + block_length - 1)/2);
    schedule.write_start = write_start(keep);
    schedule.write_end = write_end(keep);
    schedule.hop = hop;
    schedule.guard = guard;
end

function y = allpass_fft_backend(x, phi, schedule, taps, scale, opts)
%ALLPASS_FFT_BACKEND Overlap-save realization of the same time-varying FIR.
%   Only the hop samples that the block backend keeps are computed. Each is
%   a function of x(write_start-T : write_end+T) only (T = taps), so the
%   circular convolution of that segment with the zero-padded filter is
%   exact on the samples 2T+1 : 2T+hop (full-convolution index q = j+2T+1
%   for output j = 0..hop-1; wrap-around lands on indices <= 2T). Equal to
%   the block backend whenever T <= guard, i.e. whenever the block edges of
%   conv(...,'same') never reach the kept samples. Segments are processed in
%   chunks as matrices, FFTs along dimension 1.
    N = numel(x);
    T = taps;
    hop = schedule.hop;
    num_seg = numel(schedule.center);

    Nf = hop + 2*T;
    while max(factor(Nf)) > 7       % fast FFT length
        Nf = Nf + 1;
    end
    chunk = max(1, floor(opts.chunk_elements/Nf));

    n = (-T:T).';
    x_padded = [zeros(T, 1); x; zeros(Nf, 1)];
    y = zeros(N, 1);
    for first = 1:chunk:num_seg
        idx = first:min(first + chunk - 1, num_seg);
        center = schedule.center(idx);                       % 1-by-k
        write_start = schedule.write_start(idx);

        position = min(max(center + opts.offset_sign*n*scale, 1), N);   % (2T+1)-by-k
        lower_idx = min(floor(position), N - 1);
        weight = position - lower_idx;
        theta = (1 - weight).*phi(lower_idx) + weight.*phi(lower_idx + 1) - reshape(phi(center), 1, []);
        h = fftshift(ifft(ifftshift(exp(1j*theta), 1), [], 1), 1);

        source = (write_start - T) + (0:Nf-1).';             % Nf-by-k indices into x
        conv_full = ifft(fft(x_padded(source + T), [], 1) .* fft(h, Nf, 1), [], 1);
        valid = conv_full(2*T + 1 : 2*T + hop, :);
        y(write_start + (0:hop-1).') = valid;
    end
end
