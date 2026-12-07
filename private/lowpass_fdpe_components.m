function components = lowpass_fdpe_components(components, cfg)
%LOWPASS_FDPE_COMPONENTS Optional ideal low-pass on the FDPE components of order 1..P.
%   components = lowpass_fdpe_components(components, cfg)
%   components  N x (P+1) matrix, column p+1 = component of order p per symbol (column 1: mean phase)
%   With cfg.full_compensation_cutoff_hz (in Hz, default Inf), the columns 2..P+1 pass an ideal
%   low-pass with this cut-off; column 1 (mean phase) is not filtered. For P = 1 this is the
%   bandwidth-limited timing recovery with cut-off nu_TR (paper Sec. VII-D). Used by the
%   'components' realization of full_compensation.m in every mode (genie, data-aided, blind).

    if ~isfield(cfg, 'full_compensation_cutoff_hz') || ~isfinite(cfg.full_compensation_cutoff_hz)
        return
    end
    cutoff = cfg.full_compensation_cutoff_hz;
    N = size(components, 1);
    frequency = (-floor(N/2):ceil(N/2)-1).'*cfg.symbol_rate/N;
    spectrum = fftshift(fft(components(:, 2:end)), 1);
    spectrum(abs(frequency) > cutoff, :) = 0;
    components(:, 2:end) = real(ifft(ifftshift(spectrum, 1)));
end
