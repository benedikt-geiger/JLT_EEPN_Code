function filtered = bandlimit_timing_slope(slope, cfg)
%BANDLIMIT_TIMING_SLOPE Optional common ideal low-pass on the timing trajectory.
% Cutoff is in Hz at symbol rate. A zero cutoff retains the record's DC term.
% Without timing_recovery_cutoff_hz this is an exact pass-through.
    filtered = slope;
    if ~isfield(cfg,'timing_recovery_cutoff_hz')
        return
    end
    cutoff = cfg.timing_recovery_cutoff_hz;
    validateattributes(cutoff,{'numeric'},{'scalar','real','finite','nonnegative','<=',cfg.symbol_rate/2});
    if cutoff == cfg.symbol_rate/2
        return
    end
    count = numel(slope);
    frequency = (-floor(count/2):ceil(count/2)-1).'*cfg.symbol_rate/count;
    spectrum = fftshift(fft(slope(:)));
    spectrum(abs(frequency)>cutoff) = 0;
    filtered = reshape(real(ifft(ifftshift(spectrum))),size(slope));
end
