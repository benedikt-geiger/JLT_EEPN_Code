function [output, phase, slope, detail] = iterative_xcorr_recovery(rx, phase, half, cfg)
%ITERATIVE_XCORR_RECOVERY Blind decision feedback from timing-corrected symbols.
% No transmit symbols or LO phase enter this estimator. Each pass estimates
% phase from the original received signal and reapplies correction to it.
    rx = rx(:);
    phase = phase(:);
    passes = 2;
    rounds = 2;
    if isfield(cfg, 'timing_recovery_initial_phase_passes')
        passes = cfg.timing_recovery_initial_phase_passes;
    end
    if isfield(cfg, 'timing_recovery_iterations')
        rounds = cfg.timing_recovery_iterations;
    end
    validateattributes(passes, {'numeric'}, {'scalar','integer','nonnegative'});
    validateattributes(rounds, {'numeric'}, {'scalar','integer','nonnegative'});
    validateattributes(cfg.compensation_block_length, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(cfg.compensation_filter_taps, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(cfg.compensation_block_overlap, {'numeric'}, {'scalar','>=',0,'<',1});
    block = cfg.compensation_block_length;
    overlap = round(block*cfg.compensation_block_overlap);
    guard = floor(overlap/2);
    hop = block-overlap;
    if hop < 1 || guard < cfg.compensation_filter_taps
        error('timing_recovery:FilterGeometry', ...
            'Use a positive filter hop and an overlap guard at least as long as the one-sided filter taps.');
    end
    if numel(rx) < max(block, cfg.timing_recovery_blind_xcorr_block_length)
        error('timing_recovery:ShortRecord', 'Provide at least one complete filter and estimator block.');
    end
    for k = 1:passes
        decisions = decide(rx.*exp(-1j*phase), cfg.mod_order);
        phase = refine(rx, decisions, phase, cfg.CPR_window_length);
    end
    decisions = decide(rx.*exp(-1j*phase), cfg.mod_order);
    cfg.timing_recovery_xcorr_alignment = 'center';
    for k = 0:rounds
        if k > 0
            phase = refine(rx, decisions, phase, cfg.CPR_window_length);
        end
        [slope, detail] = estimate_xcorr_slope(rx.*exp(-1j*phase), decisions, half, cfg, ...
            cfg.timing_recovery_blind_xcorr_block_length, cfg.timing_recovery_blind_xcorr_akf_length);
        slope = bandlimit_timing_slope(slope,cfg);
        output = apply_a1_correction(rx, phase, slope, half, cfg);
        decisions = decide(output, cfg.mod_order);
    end
    lastStart = 1 + floor((numel(rx)-block)/hop)*hop;
    detail.valid_range = [1+guard, lastStart+guard+hop-1];
    detail.iterations = rounds;
    detail.initial_phase_passes = passes;
    % Filter-edge decisions are retained for exact study reproducibility.
    % Discard at least one filter + estimator + CPR window at either edge.
    detail.recommended_discard = (rounds+1)*(block + ...
        cfg.timing_recovery_blind_xcorr_block_length + cfg.CPR_window_length);
end

function decisions = decide(signal, order)
    decisions = qammod(qamdemod(signal, order, 'UnitAveragePower', true), ...
        order, 'UnitAveragePower', true);
end

function phase = refine(rx, decisions, previous, window)
    raw = angle(movmean(conj(decisions).*rx, window));
    phase = raw + 2*pi*round((previous-raw)/(2*pi));
end
