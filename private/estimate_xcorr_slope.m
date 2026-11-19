function [slope, detail] = estimate_xcorr_slope(rx, reference, half, cfg, blockLength, lagCount)
%ESTIMATE_XCORR_SLOPE Shared correlation estimator with explicit time alignment.
% Default 'legacy' preserves whole-block overwrite, including uncovered zeros.
% 'center' interpolates estimates at their actual observation-window centers.
    rx = rx(:);
    reference = reference(:);
    validateattributes(blockLength, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(lagCount, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(half, {'numeric'}, {'scalar','positive','finite'});
    validateattributes(cfg.compensation_block_overlap, {'numeric'}, {'scalar','>=',0,'<',1});
    alignment = 'legacy';
    if isfield(cfg, 'timing_recovery_xcorr_alignment')
        alignment = cfg.timing_recovery_xcorr_alignment;
    end
    alignment = validatestring(alignment, {'legacy','center'});
    if numel(reference) ~= numel(rx)
        error('timing_recovery:ReferenceLength', 'Receive and reference vectors must have equal lengths.');
    end
    hop = blockLength - round(cfg.compensation_block_overlap*blockLength);
    if hop < 1
        error('timing_recovery:InvalidHop', 'Reduce overlap to obtain a positive estimator hop.');
    end
    starts = (1:hop:numel(rx)-blockLength+1).';
    centers = starts + (blockLength-1)/2;
    slopes = zeros(size(starts));
    slope = zeros(size(rx));
    for k = 1:numel(starts)
        indices = starts(k):starts(k)+blockLength-1;
        correlation = xcorr(rx(indices), reference(indices), lagCount);
        spectrumPhase = fftshift(angle(fft(ifftshift(correlation))));
        coefficients = polyfit((-lagCount:lagCount).', spectrumPhase, 1);
        slopes(k) = -coefficients(1)*lagCount/half;
        if strcmp(alignment, 'legacy')
            slope(indices) = slopes(k);
        end
    end
    if strcmp(alignment, 'center')
        if isempty(starts)
            error('timing_recovery:ShortRecord', 'Provide at least one complete estimator block.');
        elseif isscalar(starts)
            slope(:) = slopes(1);
        else
            positions = min(max((1:numel(rx)).', centers(1)), centers(end));
            slope = interp1(centers, slopes, positions, 'linear');
        end
    end
    detail = struct('center', centers, 'block_slopes', slopes, 'starts', starts, 'hop', hop);
end
