%EXPORT_AKF_SCHEMES_FOR_PAPER Write the AKF of compare_AKF_schemes.m as CSV
%files for the paper figure Tex_Code/tikz/akf_instantaneous_power.tex.
%
%   Reads a results file of compare_AKF_schemes.m (Code/results/), so the
%   simulation is not repeated; rerun compare_AKF_schemes.m (run_mode 'long')
%   and this script again for a longer simulation. Without an explicit
%   results_file, the newest file of the chosen system is used, 'long'
%   runs before 'smoke' runs.
%
%   Export to Tex_Code/data/akf_instantaneous_power/, one pair per scheme
%   (names LOPC, m0 = CPR, m1 = timing recovery, m2, m3, m10):
%     <name>_simulation.csv   Lag,Lag_over_NCD,Phi,Phi_lo,Phi_hi
%                             raw AKF (mean over the independent replications,
%                             95 % t-confidence interval), on the coarse lag grid
%     <name>_theory.csv       Lag,Lag_over_NCD,Phi,Plateau
%                             exact discrete theory (calculate_theoretical_akf)
%                             on a fine lag grid; Plateau = mu^2, the level
%                             the AKF reaches for lags >= N_CD
%     run_parameters.txt      parameters of the underlying run
%   Phi is the raw autocorrelation E{sigma^2(l) sigma^2(l+Delta)} in rad^4;
%   Lag is in symbols, Lag_over_NCD = Lag/N_CD.

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk (.mat in Code/results/, CSV in Tex_Code/data/)? Default false: a plain run
% only computes, prints and plots. Set to true deliberately for a (re-)export.
save_results = false;

system_name = 'Terrestrial';                % system of the results file, see configs/system_config.m
results_file = '';                          % '' = newest file of system_name, 'long' before 'smoke'
num_fine_lags = 301;                        % lag grid of the theory curves

%% Locate and load the simulation results
results_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
if isempty(results_file)
    best_rank = 0; best_time = 0;
    candidates = dir(fullfile(results_dir, 'compare_AKF_schemes_*.mat'));
    for k = 1:numel(candidates)
        tmp = load(fullfile(results_dir, candidates(k).name), 'results');
        rr = tmp.results;
        if ~isfield(rr.cfg, 'system_name') || ~strcmp(rr.cfg.system_name, system_name)
            continue;
        end
        rank = 1 + strcmp(rr.run_mode, 'long');
        if rank > best_rank || (rank == best_rank && candidates(k).datenum > best_time)
            best_rank = rank; best_time = candidates(k).datenum;
            results_file = fullfile(results_dir, candidates(k).name);
        end
    end
    assert(~isempty(results_file), 'No compare_AKF_schemes results found for system "%s".', system_name);
end
loaded = load(results_file, 'results');
r = loaded.results;
cfg = r.cfg;
N = cfg.CD_memory;
[M, num_lags, S] = size(r.raw);
fprintf('Results file %s\n  run_mode = %s, system = %s, N_CD = %d, M = %d replications x %g symbols\n', ...
    results_file, r.run_mode, system_name, N, M, r.plan.T);

names = {'LOPC', 'm0', 'm1', 'm2', 'm3', 'm10'};
assert(numel(names) == S, 'Expected %d schemes in the results file.', numel(names));

%% Theory on a fine lag grid and simulation statistics
lags_fine = unique(round(linspace(0, r.lags(end), num_fine_lags)));
tq = tinv(0.975, M-1);
out_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Tex_Code', 'data', 'akf_instantaneous_power');
if save_results && ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

fprintf('\n%-6s %12s %12s %12s\n', 'scheme', 'mu^2 (theory)', 'rms dev [%]', 'max|z|');
for s = 1:S
    cfg_s = cfg;
    if ~isnan(r.schemes{s, 3})
        cfg_s.compensation_order = r.schemes{s, 3};
    end
    [akf_fine, mu] = calculate_theoretical_akf(lags_fine, cfg_s, r.schemes{s, 2});
    akf_coarse = calculate_theoretical_akf(r.lags, cfg_s, r.schemes{s, 2});
    assert(max(abs(akf_coarse./r.akf_theory(s, :) - 1)) < 1e-9, ...
        'Theory of %s differs from the one stored in the results file.', names{s});

    raw_mean = mean(r.raw(:, :, s), 1);
    raw_ci = tq*std(r.raw(:, :, s), 0, 1)/sqrt(M);
    assert(all(raw_mean - raw_ci > 0), 'Confidence band of %s reaches zero; not plottable on a log axis.', names{s});

    z = (raw_mean - akf_coarse)./(raw_ci/tq);
    fprintf('%-6s %12.3e %12.2f %12.2f\n', names{s}, mu^2, ...
        100*sqrt(mean((raw_mean./akf_coarse - 1).^2)), max(abs(z)));

    if save_results
        local_write_csv(fullfile(out_dir, [names{s} '_simulation.csv']), 'Lag,Lag_over_NCD,Phi,Phi_lo,Phi_hi', ...
            [r.lags(:), r.lags(:)/N, raw_mean(:), raw_mean(:) - raw_ci(:), raw_mean(:) + raw_ci(:)]);
        local_write_csv(fullfile(out_dir, [names{s} '_theory.csv']), 'Lag,Lag_over_NCD,Phi,Plateau', ...
            [lags_fine(:), lags_fine(:)/N, akf_fine(:), mu^2*ones(numel(lags_fine), 1)]);
    end
end

%% Parameters of the run
if save_results
    fid = fopen(fullfile(out_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'script = experiments/export_AKF_schemes_for_paper.m (data from experiments/compare_AKF_schemes.m)\n');
    fprintf(fid, 'results_file = %s\n', results_file);
    fprintf(fid, 'export_date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'simulation_matlab_version = %s\n', r.matlab_version);
    fprintf(fid, 'run_mode = %s\n', r.run_mode);
    fprintf(fid, 'system = %s\n', system_name);
    fprintf(fid, 'replications_M = %d\n', M);
    fprintf(fid, 'symbols_per_replication = %g\n', r.plan.T);
    fprintf(fid, 'seeds = rng(%d + r), r = 1..%d\n', r.plan.seed_offset, M);
    fprintf(fid, 'simulation lags = %d points, 0 ... %d (= %.2f N_CD)\n', num_lags, r.lags(end), r.lags(end)/N);
    fprintf(fid, 'theory lags = %d points\n', numel(lags_fine));
    fprintf(fid, 'band = 95%% t-confidence interval of the mean over the replications\n');
    fprintf(fid, 'model = LO phase path -> calculate_EEPN_distortion_power_* (instantaneous model power, no signal chain)\n');
    fprintf(fid, 'theory = calculate_theoretical_akf (exact discrete AKF, Code/Derivations/akf_derivations.tex)\n');
    fprintf(fid, 'schemes = %s\n', strjoin(cellfun(@(a, b) sprintf('%s=%s', a, b), names, r.schemes(:, 1).', 'UniformOutput', false), ', '));
    cfg_fields = fieldnames(cfg);
    for i = 1:numel(cfg_fields)
        value = cfg.(cfg_fields{i});
        if ischar(value)
            fprintf(fid, 'cfg.%s = %s\n', cfg_fields{i}, value);
        elseif isnumeric(value) && isscalar(value)
            fprintf(fid, 'cfg.%s = %.10g\n', cfg_fields{i}, value);
        end
    end
    fclose(fid);
    fprintf('\nExported to %s\n', out_dir);
else
    fprintf('save_results = false: nothing written to disk (set save_results = true at the top of the script to export).\n');
end

%% Local functions
function local_write_csv(path, header, data)
%LOCAL_WRITE_CSV Comma-separated text file with a one-line header.
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', header);
    format = [repmat('%.10g,', 1, size(data, 2)-1), '%.10g\n'];
    fprintf(fid, format, data.');
    fclose(fid);
end
