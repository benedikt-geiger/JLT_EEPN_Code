%COMPARE_TIMING_RECOVERY_BANDWIDTH Compare legacy and iterative timing recovery.
% Separate physical bandwidth from estimator observation length. Paired model
% comparisons and seed intervals distinguish Monte Carlo spread from bias.
% See docs/timing_recovery.md. The callable runner accepts small smoke sweeps.
clear; close all;
experiment_root = fileparts(mfilename('fullpath'));
addpath(experiment_root, fileparts(experiment_root), fullfile(fileparts(experiment_root),'configs'));
cfg = timing_bandwidth_config('Terrestrial', 2e5);

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);

%% Paired simulation and theory; all previous methods remain in the comparison.
% Change these options for a quick run; defaults preserve five full seeds.
options = struct('seeds',101:105,'make_plots',true);
result = run_timing_bandwidth_comparison(cfg, options);
