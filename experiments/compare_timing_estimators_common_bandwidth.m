%COMPARE_TIMING_ESTIMATORS_COMMON_BANDWIDTH Four curves with one actual cutoff.
% AWGN remains at the Terrestrial preset's 13.3 dB. All estimators use the
% same compensation filter. Data-aided and blind use the same xcorr window
% and lags. Only the timing low-pass cutoff is swept; CPR windows stay fixed.
experiment_root = fileparts(mfilename('fullpath'));
addpath(experiment_root,fileparts(experiment_root),fullfile(fileparts(experiment_root),'configs'));
cfg_common = timing_bandwidth_config('Terrestrial',1e6);
cfg_common.snr = cfg_common.snr_awgn;
cfg_common = init_parameter(cfg_common);
cfg_common = timing_recovery_preset(cfg_common,'terrestrial_iterative');
cfg_common.timing_recovery_data_aided_algorithm = 'xcorr_fft';
cfg_common.timing_recovery_xcorr_alignment = 'center';
cfg_common.timing_recovery_xcorr_block_length = cfg_common.timing_recovery_blind_xcorr_block_length;
cfg_common.timing_recovery_akf_length = cfg_common.timing_recovery_blind_xcorr_akf_length;
% Same interior as the preceding AWGN run; FFT filtering is periodic and
% these guards suppress the nonstationary estimator/filter endpoints.
cfg_common.discard_symbols_analysis = 303000;
cutoffs_common = [1e5 3e5 1e6 3e6 1e7 3e7 1e8];
seeds_common = 101:103;
result_common = run_common_timing_bandwidth(cfg_common,cutoffs_common,seeds_common);
plot_common_timing_bandwidth(result_common);
