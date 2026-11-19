%COMPARE_TIMING_RECOVERY_AWGN_LEGACY CPR-to-TR transition with channel AWGN.
% Use the Terrestrial preset's symbol-rate AWGN SNR (13.3 dB). Noise enters
% the existing channel before LO phase noise, CD compensation and matched
% filtering. Receiver settings are unchanged from the noise-free comparison.
experiment_root = fileparts(mfilename('fullpath'));
addpath(experiment_root,fileparts(experiment_root),fullfile(fileparts(experiment_root),'configs'));
cfg_awgn = timing_bandwidth_config('Terrestrial',1e6);
cfg_awgn.snr = cfg_awgn.snr_awgn;
cfg_awgn = init_parameter(cfg_awgn);
options_awgn = struct('seeds',101:103, 'blocks',[450 1000 3000 10000 30000 100000], ...
    'cutoffs',[1e5 3e5 1e6 3e6 1e7 3e7 1e8], ...
    'loop_bandwidths',[1e-4 9e-4], 'make_plots',false);
result_awgn = run_timing_bandwidth_comparison(cfg_awgn,options_awgn);
plot_timing_awgn_bandwidth(result_awgn);

