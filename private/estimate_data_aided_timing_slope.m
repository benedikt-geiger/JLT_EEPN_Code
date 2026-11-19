function a1 = estimate_data_aided_timing_slope(rx, reference, half, cfg)
%ESTIMATE_DATA_AIDED_TIMING_SLOPE Data-aided correlation timing estimate.
% Default alignment retains the original whole-block overwrite behavior.
    a1 = estimate_xcorr_slope(rx, reference, half, cfg, ...
        cfg.timing_recovery_xcorr_block_length, cfg.timing_recovery_akf_length);
end
