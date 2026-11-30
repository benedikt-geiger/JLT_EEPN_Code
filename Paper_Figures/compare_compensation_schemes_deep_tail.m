%COMPARE_COMPENSATION_SCHEMES_DEEP_TAIL Instantaneous-power CCDF of the four
%receiver stages (LO-PC, CPR, timing recovery, adaptive filtering), pushed
%further into the tail than compare_compensation_schemes.m, and exported as
%CSV for the paper figure Tex_Code/tikz/ccdf_instantaneous_power.tex.
%
%   Three curves per stage, as in Tex_Code/tex_files/04_mitigation.tex
%   (idealized, genie-aided receivers -> every mode below is 'phase_based'):
%     Simulation - full signal chain, error power via movvar over
%                  cfg.block_length_SNR_evaluation symbols.
%     Model      - instantaneous TGN model power from the same Rx_phi.
%     Theory     - generalized chi-square CCDF (saddlepoint); no sampling noise.
%   Model_block is a diagnostic only: the model power averaged over the same
%   block as the simulation, i.e. the like-for-like counterpart of the
%   Simulation curve (see Code/README.md on modelPower vs. errorPower).
%
%   compare_compensation_schemes.m builds its CCDF with ecdf on all raw
%   samples of one run (2e5 symbols, 2*N_CD discarded at both ends). Here
%   the approach of compare_CPR_modes_deep_tail.m is applied to the full
%   chain: a threshold grid fixed from the theory, per replication only the
%   counts-above-threshold plus running sum/sum-of-squares are kept (never
%   the raw samples), and a bootstrap over M independent replications gives
%   the confidence band. Replications run in parallel (parfor); every one
%   seeds rng(seed_offset + r), so the result does not depend on the number
%   of workers.
%
%   Export (profile 'production'): Tex_Code/data/ccdf_instantaneous_power/
%     <stage>_simulation.csv, <stage>_model.csv, <stage>_model_block.csv
%         header Power,CCDF,CCDF_lo,CCDF_hi
%     <stage>_theory.csv     header Power,CCDF
%     run_parameters.txt     all parameters of this run
%   with <stage> in LOPC, CPR, TR, AF. Rows of the Monte Carlo curves end
%   where fewer than min_hit_reps (10) independent replications still
%   contain an exceedance of the threshold.

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk (.mat in Code/results/, CSV in Tex_Code/data/)? Default false: a plain run
% only computes, prints and plots. Set to true deliberately for a (re-)export.
save_results = false;
if strcmp(getenv('EEPN_DEEP_TAIL_SAVE'), '1')    % same switch for matlab -batch runs
    save_results = true;
end

% 'smoke' (sanity run) | 'timing' | 'production'. Set via the environment
% variable EEPN_DEEP_TAIL_PROFILE (e.g. for matlab -batch), default 'smoke'.
profile_name = getenv('EEPN_DEEP_TAIL_PROFILE');
if isempty(profile_name)
    profile_name = 'smoke';
end

%% Profile: replication count and length
switch profile_name
    case 'smoke'
        M = 4;                              % Independent replications
        N_sim = 4e5;                        % Modulation symbols per replication
        num_workers = 0;                    % 0 = sequential on the client (no pool)
    case 'timing'                           % Production symbol count, 2 replications: timing/memory check
        M = 2;
        N_sim = 2e6;
        num_workers = 0;
    case 'production'
        % Measured throughput: ~8.6 s per 1e6 symbols with 2 workers (the
        % local 'Processes' cluster profile allows at most 2), so M = 200
        % takes about 29 min. N_sim = 1e6 (not 2e6) halves the memory per
        % worker; the 2*N_CD discarded per replication are only ~3.5 %.
        M = 200;
        N_sim = 1e6;
        num_workers = -1;                   % -1 = choose from available memory
    otherwise
        error('Unknown profile_name "%s".', profile_name);
end
seed_offset = 0;                            % Replication r uses rng(seed_offset + r)

% Optional overrides from the environment (matlab -batch, quick tests):
% EEPN_DEEP_TAIL_M, EEPN_DEEP_TAIL_N, EEPN_DEEP_TAIL_WORKERS.
M = local_env_number('EEPN_DEEP_TAIL_M', M);
N_sim = local_env_number('EEPN_DEEP_TAIL_N', N_sim);
num_workers = local_env_number('EEPN_DEEP_TAIL_WORKERS', num_workers);
if strcmp(profile_name, 'production') && ~save_results
    warning('compare_compensation_schemes_deep_tail:NotSaved', ...
        'Profile "production" with save_results = false: this run will NOT write any files.');
end

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters (same system and receiver settings as compare_compensation_schemes.m)
cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC roll-off (pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = N_sim;       % Number of modulation symbols

cfg.block_length_SNR_evaluation = 1000;     % Moving-variance window for error-power estimation

% Idealized, genie-aided receiver stages (Tex_Code/tex_files/04_mitigation.tex).
% compare_compensation_schemes.m uses CPR_mode = 'data_aided' instead.
cfg.CPR_mode = 'phase_based';
cfg.timing_recovery_mode = 'phase_based';
cfg.full_compensation_mode = 'phase_based';

cfg.compensation_order = 10;                % Polynomial order of the adaptive-filtering stage
cfg.compensation_filter_taps = 60;          % One-sided FIR taps (see compare_timing_recovery_modes.m)
cfg.compensation_block_length = 1000;       % Block length for the overlap-add FDPE filter
cfg.compensation_block_overlap = 0.95;      % Block overlap ratio for the overlap-add FDPE filter

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);   % >= one filter block (the overlap-add filter leaves the first/last block half empty; matters for N_CD < 500, e.g. 'ZR')

stage_names = {'LOPC', 'CPR', 'TR', 'AF'};
num_stages = numel(stage_names);
kind_names = {'simulation', 'model', 'model_block'};
num_kinds = numel(kind_names);

fprintf('Profile "%s": M = %d replications x %g symbols, CD_memory = %d symbols, discard = %d symbols\n', ...
    profile_name, M, N_sim, cfg.CD_memory, cfg.discard_symbols_analysis);

%% Theory per stage: eigenvalues, moments, and the threshold grid
% The grid is fixed up front from the theory (never derived from data). It
% starts at a small fraction of the mean and ends where the theoretical CCDF
% falls below target_ccdf_depth. The same grid is used for the counts of
% all replications and for the exported theory curve.
NumGridPoints = 500;
target_ccdf_depth = 1e-9;
grid_start_fraction = 0.02;                 % Grid starts at this fraction of the mean

lambda = cell(1, num_stages);
lambda{1} = calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg);
lambda{2} = calculate_theoretical_eigenvalues_CPR(cfg);
lambda{3} = calculate_theoretical_eigenvalues_compensation(cfg, 1);
lambda{4} = calculate_theoretical_eigenvalues_compensation(cfg, cfg.compensation_order);

mean_theory = zeros(1, num_stages);
var_theory = zeros(1, num_stages);
t_grid = zeros(NumGridPoints, num_stages);
ccdf_theory = zeros(NumGridPoints, num_stages);

tic;
for s = 1:num_stages
    [mean_theory(s), var_theory(s)] = calculate_theoretical_moments(lambda{s}, cfg);

    t_max = mean_theory(s) + 10*sqrt(var_theory(s));
    while local_theory_ccdf(t_max, lambda{s}, cfg) > target_ccdf_depth
        t_max = t_max*2;
    end
    % Tighten the doubled bracket by bisection (in log-CCDF) to about 1 %.
    t_lo = t_max/2;
    t_hi = t_max;
    while t_hi/t_lo > 1.01
        t_mid = sqrt(t_lo*t_hi);
        if local_theory_ccdf(t_mid, lambda{s}, cfg) > target_ccdf_depth
            t_lo = t_mid;
        else
            t_hi = t_mid;
        end
    end

    t_grid(:, s) = linspace(grid_start_fraction*mean_theory(s), t_hi, NumGridPoints).';
    for g = 1:NumGridPoints
        ccdf_theory(g, s) = local_theory_ccdf(t_grid(g, s), lambda{s}, cfg);
    end
end
fprintf('Theory (eigenvalues, moments, grid, CCDF on %d points x %d stages): %.1f s\n', ...
    NumGridPoints, num_stages, toc);

%% Parallel pool
if num_workers < 0
    try
        [~, sysmem] = memory;
        available_gb = sysmem.PhysicalMemory.Available/2^30;
    catch
        available_gb = 8;
    end
    bytes_per_symbol = 700;                 % Peak memory of one replication, rough upper estimate
    gb_per_worker = N_sim*bytes_per_symbol/2^30;
    num_workers = max(1, min(feature('numcores'), floor(0.6*available_gb/gb_per_worker)));
    fprintf('%.1f GB available, ~%.1f GB per worker -> %d workers\n', available_gb, gb_per_worker, num_workers);
end
if num_workers > 0
    % Stay within the NumWorkers limit of the local 'Processes' cluster
    % profile (a MATLAB setting of the machine, not changed here).
    num_workers = min(num_workers, parcluster('Processes').NumWorkers);
end
if num_workers > 0
    pool = gcp('nocreate');
    if ~isempty(pool) && pool.NumWorkers ~= num_workers
        delete(pool);
        pool = [];
    end
    if isempty(pool)
        parpool('Processes', num_workers);
    end
end

%% Independent replications: Simulation and Model on the same realization
queue = parallel.pool.DataQueue;
afterEach(queue, @(~) local_report_progress(M));
local_report_progress(M, true);

results = cell(M, 1);
tic;
parfor (r = 1:M, num_workers)
    results{r} = run_paired_replication(cfg, seed_offset + r, t_grid);
    send(queue, r);
end
elapsed = toc;
fprintf('\nRan M = %d replications in %.1f s (%.1f s per replication, %d workers).\n', ...
    M, elapsed, elapsed/M, max(num_workers, 1));

%% Pool the replications
counts_rep = zeros(M, NumGridPoints, num_stages, num_kinds);
n_rep = zeros(M, num_stages, num_kinds);
sum_rep = zeros(M, num_stages, num_kinds);
sumsq_rep = zeros(M, num_stages, num_kinds);
for r = 1:M
    counts_rep(r, :, :, :) = results{r}.counts;
    n_rep(r, :, :) = results{r}.n;
    sum_rep(r, :, :) = results{r}.sum;
    sumsq_rep(r, :, :) = results{r}.sumsq;
end
clear results;

total_n = squeeze(sum(n_rep, 1));           % num_stages x num_kinds
mean_mc = squeeze(sum(sum_rep, 1))./total_n;
var_mc = (squeeze(sum(sumsq_rep, 1)) - squeeze(sum(sum_rep, 1)).^2./total_n)./(total_n - 1);

% Pooled CCDF = total counts above threshold / total samples. The band is a
% bootstrap over the replications (resample the M replications with
% replacement, pool, take the 5th/95th percentile): the percentiles of the
% M per-replication CCDFs themselves would be 0 as soon as one replication
% sees no exceedance, which caps the depth at the length of one replication.
% A grid point counts as reliable once at least min_hit_reps independent
% replications contain an exceedance.
num_bootstrap = 1000;
min_hit_reps = min(10, M);
rng(12345);
bootstrap_weights = zeros(num_bootstrap, M);        % times replication r is drawn in resample b
for b = 1:num_bootstrap
    bootstrap_weights(b, :) = histcounts(randi(M, 1, M), 0.5:1:M+0.5);
end

ccdf_pooled = zeros(NumGridPoints, num_stages, num_kinds);
ccdf_lo = zeros(NumGridPoints, num_stages, num_kinds);
ccdf_hi = zeros(NumGridPoints, num_stages, num_kinds);
reliable = false(NumGridPoints, num_stages, num_kinds);
for s = 1:num_stages
    for k = 1:num_kinds
        counts_sk = counts_rep(:, :, s, k);
        ccdf_pooled(:, s, k) = sum(counts_sk, 1).'/total_n(s, k);
        ccdf_boot = (bootstrap_weights*counts_sk)./(bootstrap_weights*n_rep(:, s, k));
        ccdf_lo(:, s, k) = local_percentile(ccdf_boot, 5);
        ccdf_hi(:, s, k) = local_percentile(ccdf_boot, 95);
        reliable(:, s, k) = sum(counts_sk > 0, 1).' >= min_hit_reps;
    end
end

%% Mean and variance: Simulation vs. Model vs. Theory
for s = 1:num_stages
    fprintf('%-4s mean: Sim=%.3e, Model=%.3e, Model_block=%.3e, Theory=%.3e | var: Sim=%.3e, Model=%.3e, Theory=%.3e\n', ...
        stage_names{s}, mean_mc(s, 1), mean_mc(s, 2), mean_mc(s, 3), mean_theory(s), ...
        var_mc(s, 1), var_mc(s, 2), var_theory(s));
end
assert(all(diff(mean_mc(:, 2)) <= 0), 'Expected mean(LO-PC) >= mean(CPR) >= mean(TR) >= mean(AF).');
disp('Sanity check passed: LO-PC >= CPR >= timing recovery >= adaptive filtering.');

%% Tail agreement: threshold power at fixed CCDF levels (reliable rows only)
levels = [1e-1 1e-2 1e-3 1e-4];
fprintf('\nThreshold power at CCDF level; ratios Sim/Model_block and Model/Theory (NaN = not reached):\n');
fprintf('%-4s', 'stage');
for lv = levels
    fprintf('  %8s %8s', sprintf('S/Mb@%.0e', lv), sprintf('M/Th@%.0e', lv));
end
fprintf('\n');
for s = 1:num_stages
    fprintf('%-4s', stage_names{s});
    for lv = levels
        t_sim = local_threshold_at(t_grid(:, s), ccdf_pooled(:, s, 1).*reliable(:, s, 1), lv);
        t_mb = local_threshold_at(t_grid(:, s), ccdf_pooled(:, s, 3).*reliable(:, s, 3), lv);
        t_mod = local_threshold_at(t_grid(:, s), ccdf_pooled(:, s, 2).*reliable(:, s, 2), lv);
        t_th = local_threshold_at(t_grid(:, s), ccdf_theory(:, s), lv);
        fprintf('  %8.3f %8.3f', t_sim/t_mb, t_mod/t_th);
    end
    fprintf('\n');
end

reached_depth = zeros(num_stages, num_kinds);
for s = 1:num_stages
    for k = 1:num_kinds
        reached_depth(s, k) = min([1; ccdf_pooled(reliable(:, s, k), s, k)]);
    end
end
fprintf('\nReached CCDF depth (smallest exported value), rows = stages, columns = Sim/Model/Model_block:\n');
disp(reached_depth);

%% Export
if save_results
    script_dir = fileparts(mfilename('fullpath'));
    if strcmp(profile_name, 'production')
        out_dir = fullfile(script_dir, '..', '..', 'Tex_Code', 'data', 'ccdf_instantaneous_power');
    else
        out_dir = fullfile(tempdir, 'ccdf_instantaneous_power_smoke');
    end
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    for s = 1:num_stages
        for k = 1:num_kinds
            valid = reliable(:, s, k);
            local_write_csv(fullfile(out_dir, sprintf('%s_%s.csv', stage_names{s}, kind_names{k})), ...
                'Power,CCDF,CCDF_lo,CCDF_hi', ...
                [t_grid(valid, s), ccdf_pooled(valid, s, k), ccdf_lo(valid, s, k), ccdf_hi(valid, s, k)]);
        end
        valid = isfinite(ccdf_theory(:, s)) & ccdf_theory(:, s) > 0;
        local_write_csv(fullfile(out_dir, sprintf('%s_theory.csv', stage_names{s})), ...
            'Power,CCDF', [t_grid(valid, s), ccdf_theory(valid, s)]);
    end

    fid = fopen(fullfile(out_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'script = experiments/compare_compensation_schemes_deep_tail.m\n');
    fprintf(fid, 'profile = %s\n', profile_name);
    fprintf(fid, 'date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'matlab_version = %s\n', version);
    fprintf(fid, 'replications_M = %d\n', M);
    fprintf(fid, 'symbols_per_replication = %g\n', N_sim);
    fprintf(fid, 'seeds = rng(%d + r), r = 1..%d\n', seed_offset, M);
    fprintf(fid, 'num_workers = %d\n', num_workers);
    fprintf(fid, 'grid_points = %d, grid from %.2f x theoretical mean to theoretical CCDF = %g\n', ...
        NumGridPoints, grid_start_fraction, target_ccdf_depth);
    fprintf(fid, 'band = 5th/95th percentile of %d bootstrap resamples of the %d replications (rng 12345)\n', num_bootstrap, M);
    fprintf(fid, 'rows kept while at least %d replications contain an exceedance\n', min_hit_reps);
    fprintf(fid, 'simulation = full chain, receiver modes phase_based, error power by movvar(block = %d)\n', ...
        cfg.block_length_SNR_evaluation);
    fprintf(fid, 'model = instantaneous TGN model power + system noise; model_block = movmean of it over the same block\n');
    fprintf(fid, 'theory = saddlepoint CCDF of the generalized chi-square (EEPN power only, no system noise)\n');
    cfg_fields = fieldnames(cfg);
    for i = 1:numel(cfg_fields)
        value = cfg.(cfg_fields{i});
        if ischar(value)
            fprintf(fid, 'cfg.%s = %s\n', cfg_fields{i}, value);
        elseif isnumeric(value) && isscalar(value)
            fprintf(fid, 'cfg.%s = %.10g\n', cfg_fields{i}, value);
        end
    end
    for s = 1:num_stages
        fprintf(fid, 'stage %s: mean Sim/Model/Model_block/Theory = %.4e / %.4e / %.4e / %.4e, var Sim/Model/Theory = %.4e / %.4e / %.4e\n', ...
            stage_names{s}, mean_mc(s, 1), mean_mc(s, 2), mean_mc(s, 3), mean_theory(s), ...
            var_mc(s, 1), var_mc(s, 2), var_theory(s));
        fprintf(fid, 'stage %s: total samples (autocorrelated) Sim/Model = %d / %d, reached CCDF Sim/Model = %.2e / %.2e\n', ...
            stage_names{s}, total_n(s, 1), total_n(s, 2), reached_depth(s, 1), reached_depth(s, 2));
    end
    fclose(fid);
    fprintf('\nExported to %s\n', out_dir);
else
    fprintf('save_results = false: nothing written to disk (set save_results = true at the top of the script to export).\n');
end

%% Quick look (the paper figure is Tex_Code/tikz/ccdf_instantaneous_power.tex)
stage_colors = lines(num_stages);
figure(); hold on;
for s = 1:num_stages
    for k = 1:2
        style = {'-', '--'};
        semilogy(t_grid(reliable(:, s, k), s), ccdf_pooled(reliable(:, s, k), s, k), style{k}, ...
            'Color', stage_colors(s, :), 'LineWidth', 1.5);
    end
    valid = isfinite(ccdf_theory(:, s)) & ccdf_theory(:, s) > 0;
    semilogy(t_grid(valid, s), ccdf_theory(valid, s), ':', 'Color', stage_colors(s, :), 'LineWidth', 1.5);
end
set(gca, 'YScale', 'log');
ylim([min(reached_depth(:, 1))/3 1]);
xlabel('Distortion power'); ylabel('CCDF'); grid on;
title(sprintf('CCDF of the instantaneous EEPN power (%s): solid = Sim, dashed = Model, dotted = Theory', profile_name));
legend(stage_names, 'Location', 'northeast');

%% Local functions
function out = run_paired_replication(cfg, seed, t_grid)
%RUN_PAIRED_REPLICATION One independent replication: signal chain, the four
%   receiver stages, and the model power on the same LO phase. Returns only
%   counts-above-threshold on t_grid, sample counts, and sums, so nothing
%   proportional to the number of symbols outlives the call.
%   Dimensions of the returned fields: [grid x stage x kind], [stage x kind]
%   with kind 1 = Simulation, 2 = Model (instantaneous), 3 = Model_block.
    rng(seed);
    discard = cfg.discard_symbols_analysis;
    trim = @(x) x(discard+1:end-discard);
    block = cfg.block_length_SNR_evaluation;

    [Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);

    Rx_stage = cell(1, 4);
    Rx_stage{1} = LO_phase_cancellation(Rx_symbols, Rx_phi, cfg);
    Rx_stage{2} = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg);
    model_stage = cell(1, 4);
    model_stage{1} = calculate_EEPN_distortion_power_LO_phase_cancellation(Rx_phi, cfg);
    model_stage{2} = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
    [Rx_stage{3}, model_stage{3}] = timing_recovery(Rx_symbols, [], Tx_symbols, Rx_phi, cfg);
    [Rx_stage{4}, model_stage{4}] = full_compensation(Rx_symbols, Tx_symbols, Rx_phi, cfg);
    clear Rx_symbols Rx_phi;

    G = size(t_grid, 1);
    out.counts = zeros(G, 4, 3);
    out.n = zeros(4, 3);
    out.sum = zeros(4, 3);
    out.sumsq = zeros(4, 3);
    for s = 1:4
        samples = {estimate_moving_error_power(Rx_stage{s}, Tx_symbols, cfg), ...
            cfg.system_noise_power + trim(model_stage{s}(:)), ...
            cfg.system_noise_power + trim(movmean(model_stage{s}(:), block))};
        for k = 1:3
            x = samples{k};
            out.counts(:, s, k) = local_counts_above(x, t_grid(:, s));
            out.n(s, k) = numel(x);
            out.sum(s, k) = sum(x);
            out.sumsq(s, k) = sum(x.^2);
        end
    end
end

function counts_above = local_counts_above(samples, t_grid)
%LOCAL_COUNTS_ABOVE Number of samples >= each (increasing) threshold in
%   t_grid, via histcounts over [-Inf, t_1, ..., t_G, Inf]: the samples in
%   bins k+1..G+1 are the ones at or above t_k. Replaces the sort + interp1
%   step of compare_CPR_modes_deep_tail.m, which sorts every replication.
    edges = [-inf; t_grid(:); inf];
    bin_counts = histcounts(samples(:), edges);
    from_top = cumsum(bin_counts, 'reverse');
    counts_above = from_top(2:end).';
end

function q = local_percentile(matrix, p)
%LOCAL_PERCENTILE Column-wise percentile across rows (replications), via
%   linear interpolation between order statistics (same as in
%   compare_CPR_modes_deep_tail.m).
    Mrows = size(matrix, 1);
    s = sort(matrix, 1);
    if Mrows == 1
        q = s(:);
        return;
    end
    rank = (p/100)*(Mrows-1) + 1;
    lo_idx = min(max(floor(rank), 1), Mrows);
    hi_idx = min(max(ceil(rank), 1), Mrows);
    frac = rank - floor(rank);
    q = s(lo_idx, :).*(1-frac) + s(hi_idx, :).*frac;
    q = q(:);
end

function ccdf = local_theory_ccdf(t, lambda, cfg)
%LOCAL_THEORY_CCDF calculate_theoretical_ccdf at one point; NaN where the
%   saddlepoint root-find or the approximation is undefined.
    try
        ccdf = calculate_theoretical_ccdf(t, lambda, cfg);
    catch
        ccdf = NaN;
    end
    if ~isfinite(ccdf)
        ccdf = NaN;
    end
end

function t_level = local_threshold_at(t, ccdf, level)
%LOCAL_THRESHOLD_AT Power at which a decreasing CCDF curve crosses `level`
%   (log-linear interpolation); NaN if the curve does not reach that level.
    valid = isfinite(ccdf) & ccdf > 0;
    if nnz(valid) < 2 || min(ccdf(valid)) > level
        t_level = NaN;
        return;
    end
    [c, ia] = unique(ccdf(valid));
    tv = t(valid);
    t_level = interp1(log10(c), tv(ia), log10(level));
end

function local_write_csv(path, header, data)
%LOCAL_WRITE_CSV Comma-separated text file with a one-line header.
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', header);
    format = [repmat('%.10g,', 1, size(data, 2)-1), '%.10g\n'];
    fprintf(fid, format, data.');
    fclose(fid);
end

function value = local_env_number(name, default)
%LOCAL_ENV_NUMBER Numeric value of an environment variable, or the default.
    text = getenv(name);
    if isempty(text)
        value = default;
    else
        value = str2double(text);
    end
end

function local_report_progress(M, reset)
%LOCAL_REPORT_PROGRESS Progress line per finished replication (parfor
%   workers cannot print to the client console, so they send to a DataQueue).
    persistent done timer
    if nargin > 1 && reset
        done = 0;
        timer = tic;
        return;
    end
    done = done + 1;
    fprintf('Replication %d/%d done (%.0f s elapsed)\n', done, M, toc(timer));
end
