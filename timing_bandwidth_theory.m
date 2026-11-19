function theory = timing_bandwidth_theory(cfg, cutoffs)
%TIMING_BANDWIDTH_THEORY Exact discrete-window means and slope PSD in units/Hz.
% continuous_power integrates over continuous temporal frequency. grid_power
% uses the record's FFT grid (including its DC bin); it is a spectral-grid
% approximation, not an exact finite-record covariance calculation.
    n = cfg.CD_memory + 1;
    count = cfg.num_transmission_symbols;
    validateattributes(n, {'numeric'}, {'scalar','integer','>=',3});
    validateattributes(count, {'numeric'}, {'scalar','integer','>=',n});
    validateattributes(cutoffs, {'numeric'}, {'vector','real','nonnegative','finite','<=',cfg.symbol_rate/2});
    variance = 2*pi*cfg.linewidth/cfg.symbol_rate;
    gain = (n^2-1)/12;
    j = (1:n-1).';
    kernel = 6*j.*(n-j)/(n*(n^2-1));
    frequency = (-floor(count/2):ceil(count/2)-1).'*cfg.symbol_rate/count;
    psd = variance/cfg.symbol_rate*abs(fftshift(fft(kernel, count))).^2;
    meanCPR = variance*(n^2-1)/(6*n);
    meanTR = variance*(n^2-4)/(15*n);
    correlation = real(ifft(abs(fft(kernel, 2^nextpow2(2*numel(kernel)-1))).^2));
    lag = (1:numel(kernel)-1).';
    continuous = zeros(size(cutoffs));
    grid = continuous;
    for k = 1:numel(cutoffs)
        normalized = cutoffs(k)/cfg.symbol_rate;
        passVariance = variance*(2*normalized*correlation(1) + ...
            2*sum(correlation(2:numel(kernel)).*sin(2*pi*normalized*lag)./(pi*lag)));
        continuous(k) = meanTR + gain*max(0, variance*sum(kernel.^2)-passVariance);
        grid(k) = meanTR + gain*sum(psd(abs(frequency)>cutoffs(k)))*cfg.symbol_rate/count;
    end
    theory = struct('mean_CPR', meanCPR, 'mean_TR', meanTR, 'projection_gain', gain, ...
        'frequency', frequency, 'slope_psd', psd, 'increment_kernel', kernel, ...
        'continuous_power', continuous, 'grid_power', grid, 'cutoffs', cutoffs);
end
