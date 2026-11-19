%COMPARE_TIMING_RECOVERY_AWGN_BANDWIDTH Simplified comparison with one cutoff.
% Two simulation references, phase-based and data-aided timing, blind DD
% with one/two feedback iterations, and the HIWI prediction.
% The former block-length sweep remains in compare_timing_recovery_awgn_legacy.
run(fullfile(fileparts(mfilename('fullpath')),'compare_timing_estimators_common_bandwidth.m'));
result_awgn = result_common;
