%EXPORT_BLOCKLENGTH_COMPOUND_FOR_PAPER Reference curve "instantaneous EEPN error
%power |e_l|^2" for the block-length CCDF figure (fig:block:ccdf).
%
%   Adds to the CCDFs of the block-averaged EEPN distortion power
%   (export_blocklength_for_paper.m, data/blocklength/<case>_ccdf_*.csv) the
%   CCDF of |e_l|^2 on the same normalized grid PowerNorm = power / E{sigma2_EEPN,l}:
%     - full-chain simulation with probabilistically shaped 64QAM (as in
%       compare_error_power_compound.m, fig:instantaneous:error_power),
%     - compound distribution Pr{|e_l|^2 > z} = E{exp(-z/sigma2_EEPN,l)}
%       (paper eq. TGN:compound_ccdf) from the exact eigenvalues.
%   Cases LO-PC, CPR (P=0), TR (P=1), Terrestrial preset (N_CD = cfg.CD_memory+1).
%
%   Export (only if save_results; or EEPN_BLOCK_COMPOUND_SAVE=1) to Tex_Code/data/blocklength/:
%     <case>_ccdf_error_power.csv   PowerNorm,CCDF_sim,CCDF_theory   (sim nan below min_hits exceedances)
%     run_parameters_compound.txt

clear; close all;
addpath('..'); addpath('../configs');
rng(11);

save_results = false;
if strcmp(getenv('EEPN_BLOCK_COMPOUND_SAVE'), '1')
    save_results = true;
end
num_symbols = 1e6;                           % full chain, one realization per symbol set
if ~isempty(getenv('EEPN_BLOCK_COMPOUND_SYMBOLS'))
    num_symbols = str2double(getenv('EEPN_BLOCK_COMPOUND_SYMBOLS'));
end
min_hits = 20;

data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Tex_Code', 'data', 'blocklength');
case_files = {'LOPC', 'CPR', 'TR'};

%% System configuration (as compare_error_power_compound.m, AF dropped)
cfg = system_config('Terrestrial');          % noise-free: isolates EEPN
cfg.mod_order = 64;
cfg.oversampling_factor = 2;
cfg.RRC_roll_off = 0.01;
cfg.RRC_span = 200;
cfg.num_transmission_symbols = num_symbols;
entropy_target = 5;
cfg.CPR_window_length = 500;
cfg.CPR_mode = 'phase_based';
cfg.compensation_order = 1;
cfg.compensation_filter_taps = 60;
cfg.compensation_block_length = 1000;
cfg.compensation_block_overlap = 0.95;
cfg.timing_recovery_mode = 'phase_based';
cfg.timing_recovery_data_aided_algorithm = 'xcorr_fft';
cfg.timing_recovery_akf_length = 30;
cfg.timing_recovery_xcorr_block_length = 450;
cfg = init_parameter(cfg);
discard_n = max(2*cfg.CD_memory, cfg.compensation_block_length);
cut = @(x) x(discard_n+1:end-discard_n);

%% Shaped 64QAM (Maxwell-Boltzmann)
const = qammod((0:cfg.mod_order-1).', cfg.mod_order);
mb = @(nu) exp(-nu*abs(const).^2)/sum(exp(-nu*abs(const).^2));
H = @(p) -sum(p.*log2(p));
nu = fzero(@(nu) H(mb(nu)) - entropy_target, [0 1]);
p = mb(nu);
const = const/sqrt(sum(p.*abs(const).^2));
cfg.Tx_symbols = const(discretize(rand(cfg.num_transmission_symbols, 1), [0; cumsum(p)]));

%% Full chain
tic;
[Rx, Tx, Rx_phi, Rx_up] = generate_received_symbols(cfg);
e = cell(1, 3);
e{1} = LO_phase_cancellation(Rx, Rx_phi, cfg) - Tx;
e{2} = CPR(Rx, Tx, Rx_phi, cfg) - Tx;
e{3} = timing_recovery(Rx, Rx_up, Tx, Rx_phi, cfg) - Tx;
fprintf('Full chain (%g symbols): %.1f s\n', num_symbols, toc);

%% Theory and simulation on the grid of the block-length CSVs
lambda = {calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg), ...
          calculate_theoretical_eigenvalues_CPR(cfg), ...
          calculate_theoretical_eigenvalues_compensation(cfg, 1)};
out = cell(1, 3);
for c = 1:3
    T = readmatrix(fullfile(data_dir, [case_files{c} '_ccdf_simulation.csv']), 'NumHeaderLines', 1);
    z = T(:, 2);                             % PowerNorm
    mu = calculate_theoretical_moments(lambda{c}, cfg);
    e2 = cut(abs(e{c}).^2)/mu;
    cnt = sum(e2 > z.', 1).';
    sim = cnt/numel(e2);
    sim(cnt < min_hits) = nan;
    th = compound_ccdf(z, lambda{c}, mu, cfg);
    out{c} = [z, sim, th];
    fprintf('%-5s mean|e|^2/E{sigma2} = %.3f, CCDF at 2/4: sim %.3g/%.3g, theory %.3g/%.3g\n', case_files{c}, ...
        mean(e2), interp1(z, sim, 2), interp1(z, sim, 4), interp1(z, th, 2), interp1(z, th, 4));
end

%% Export
if save_results
    for c = 1:3
        fid = fopen(fullfile(data_dir, [case_files{c} '_ccdf_error_power.csv']), 'w');
        fprintf(fid, 'PowerNorm,CCDF_sim,CCDF_theory\n');
        fprintf(fid, '%.10g,%.10g,%.10g\n', out{c}.');
        fclose(fid);
    end
    fid = fopen(fullfile(data_dir, 'run_parameters_compound.txt'), 'w');
    fprintf(fid, 'script = experiments/export_blocklength_compound_for_paper.m\n');
    fprintf(fid, 'date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'system = Terrestrial, N_CD = %d, symbols = %g, MB-64QAM entropy %g bit, rng(11)\n', ...
        cfg.CD_memory+1, num_symbols, entropy_target);
    fprintf(fid, 'grid = PowerNorm of <case>_ccdf_simulation.csv; simulation nan below %d exceedances\n', min_hits);
    fprintf(fid, 'theory = compound CCDF E{exp(-z/sigma2)}, generalized chi-square by saddlepoint, exact eigenvalues\n');
    fclose(fid);
    fprintf('Exported to %s\n', data_dir);
else
    fprintf('save_results = false: nothing written.\n');
end

%% Local functions
function P = compound_ccdf(z, lambda, mu, cfg)
%COMPOUND_CCDF Pr{|e|^2 > z mu} = E{exp(-z mu / S)}, S generalized chi-square
%   (copied from compare_error_power_compound.m).
    s = mu*logspace(-3, log10(30), 600);
    F = zeros(size(s));
    for k = 1:numel(s)
        try
            F(k) = 1 - calculate_theoretical_ccdf(s(k), lambda, cfg);
        catch
            F(k) = double(k > numel(s)/2);
        end
    end
    F = min(max(F, 0), 1);
    P = zeros(size(z));
    for k = 1:numel(z)
        x = z(k)*mu;
        g = F.*(x./s).*exp(-x./s);
        P(k) = 1 - trapz(log(s), g) - (1 - exp(-x/s(end)));
    end
    P(z <= 0) = 1;
end
