%COMPARE_TIMING_RECOVERY_LOW_BANDWIDTH Extend the sweep toward the CPR limit.
% Longer records permit 100000-symbol observation blocks and a common interior.
% The smallest FFT cutoff still retains DC; zero timing correction is checked
% separately against the CPR waveform in result.zero_timing_max_error.
experiment_root = fileparts(mfilename('fullpath'));
addpath(experiment_root,fileparts(experiment_root),fullfile(fileparts(experiment_root),'configs'));
cfg_low = timing_bandwidth_config('Terrestrial', 1e6);
options_low = struct('seeds',101:103, 'blocks',[450 1e4 3e4 1e5], ...
    'cutoffs',[1e3 1e4 1e5 1e6 1e7 1e8], ...
    'loop_bandwidths',[1e-6 1e-5 1e-4 9e-4], 'make_plots',true);
result_low = run_timing_bandwidth_comparison(cfg_low,options_low);
fprintf('Zero timing correction vs CPR: maximum sample error %.3g\n', ...
    max(result_low.zero_timing_max_error));
