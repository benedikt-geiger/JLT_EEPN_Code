function a1 = estimate_blind_timing_slope_xcorr(rx, half, cfg)
%ESTIMATE_BLIND_TIMING_SLOPE_XCORR Legacy hard-decision correlation estimate.
    rx = rx(:);
    constellation = qammod((0:cfg.mod_order-1).', cfg.mod_order, 'UnitAveragePower', true);
    [~, index] = min(abs(rx-constellation.').^2, [], 2);
    decisions = constellation(index);
    a1 = estimate_xcorr_slope(rx, decisions, half, cfg, ...
        cfg.timing_recovery_blind_xcorr_block_length, cfg.timing_recovery_blind_xcorr_akf_length);
end
