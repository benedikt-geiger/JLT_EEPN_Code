%EXPORT_ERROR_POWER_CCDF_FOR_PAPER CCDF of the instantaneous EEPN error power |e_l|^2 for the
%paper figure fig:instantaneous:error_power (tikz/ccdf_error_power.tex), as CSV.
%
%   Successor of compare_error_power_compound.m (same chain and theory), restructured for the
%   paper: the four fixed cases LO-PC, CPR (P = 0), TR (P = 1) and higher-order compensation
%   with P = 8, and all powers normalized to the mean EEPN distortion power of LO-PC,
%   E{sigma2_EEPN,l}|LO-PC, so that the figure shows how far each case lies from it.
%     - theory (always, seconds): compound distribution Pr{|e_l|^2 > z} = E{exp(-z/sigma2_EEPN,l)}
%       from the exact eigenvalues, and AWGN of the same mean power (exponential),
%     - simulation (only if run_simulation, a few minutes): full chain with Maxwell-Boltzmann
%       shaped and with uniform 64QAM, noise-free (cfg.snr = 1300 dB), genie-aided (phase_based).
%
%   Switches (environment variables, so that the script can be run unchanged):
%     EEPN_ERRCCDF_SAVE=1   write the CSVs (default: nothing written)
%     EEPN_ERRCCDF_SIM=1    run the full-chain simulation (default: theory only)
%     EEPN_ERRCCDF_DIR      output folder (default: Tex_Code/data/ccdf_error_power)
%   Output, per case <c> in {LOPC, CPR, TR, AF}:
%     <c>_theory.csv       PowerNorm,Compound,AWGN,GenChi2 (CCDF of sigma2_EEPN,l, generalized chi-square)
%     <c>_simulation.csv   PowerNorm,Shaped,Uniform   (only with the simulation; CCDF = 0 rows dropped)
%     run_parameters.txt
%   PowerNorm = |e_l|^2 / E{sigma2_EEPN,l}|LO-PC.
%   Mapping: cfg.compensation_order = P, cfg.CD_memory+1 = N_CD.

clear; close all;
addpath('..'); addpath('../configs');
rng(11);

save_results = strcmp(getenv('EEPN_ERRCCDF_SAVE'), '1');
run_simulation = strcmp(getenv('EEPN_ERRCCDF_SIM'), '1');
out_dir = getenv('EEPN_ERRCCDF_DIR');
if isempty(out_dir)
    out_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Tex_Code', 'data', 'ccdf_error_power');
end

%% System configuration (as compare_error_power_compound.m, P = 8)
cfg = system_config('Terrestrial');          % noise-free (cfg.snr = 1300 dB): isolates EEPN
cfg.mod_order = 64;
cfg.oversampling_factor = 2;
cfg.RRC_roll_off = 0.01;
cfg.RRC_span = 200;
cfg.num_transmission_symbols = 1e6;
entropy_target = 5;                          % bit per 2D symbol of the shaped 64QAM

cfg.CPR_window_length = 500;
cfg.CPR_mode = 'phase_based';
cfg.compensation_order = 8;
cfg.compensation_filter_taps = 60;
cfg.compensation_block_length = 1000;
cfg.compensation_block_overlap = 0.95;
cfg.timing_recovery_mode = 'phase_based';
cfg.timing_recovery_data_aided_algorithm = 'xcorr_fft';
cfg.timing_recovery_akf_length = 30;
cfg.timing_recovery_xcorr_block_length = 450;
cfg.full_compensation_mode = 'phase_based';
cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';
cfg.full_compensation_akf_length = 50;
cfg = init_parameter(cfg);

cases = {'LOPC', 'CPR', 'TR', 'AF'};
num_cases = numel(cases);

%% Theory: eigenvalues, mean, compound CCDF, AWGN
lambda = {calculate_theoretical_eigenvalues_LO_phase_cancellation(cfg), ...
          calculate_theoretical_eigenvalues_CPR(cfg), ...
          calculate_theoretical_eigenvalues_compensation(cfg, 1), ...
          calculate_theoretical_eigenvalues_compensation(cfg, cfg.compensation_order)};
mean_theory = zeros(1, num_cases);
for c = 1:num_cases
    mean_theory(c) = calculate_theoretical_moments(lambda{c}, cfg);
end
mean_ref = mean_theory(1);                   % E{sigma2_EEPN,l} of LO-PC
fprintf('Mean EEPN distortion power / LO-PC: %s\n', mat2str(mean_theory/mean_ref, 4));

xn = logspace(-3, log10(30), 300);           % PowerNorm grid
x = xn*mean_ref;
ccdf_compound = zeros(num_cases, numel(x));
ccdf_awgn = zeros(num_cases, numel(x));
ccdf_sigma = zeros(num_cases, numel(x));
for c = 1:num_cases
    t0 = tic;
    ccdf_compound(c, :) = compound_ccdf(x/mean_theory(c), lambda{c}, mean_theory(c), cfg);
    ccdf_awgn(c, :) = exp(-x/mean_theory(c));
    for k = 1:numel(x)                       % EEPN distortion power itself (generalized chi-square)
        try
            ccdf_sigma(c, k) = calculate_theoretical_ccdf(x(k), lambda{c}, cfg);
        catch
            ccdf_sigma(c, k) = NaN;          % saddlepoint failure only far in the tails
        end
    end
    fprintf('%-5s theory %.1f s\n', cases{c}, toc(t0));
end

%% Simulation (optional): full chain, shaped and uniform 64QAM
ccdf_shaped = nan(num_cases, numel(x));
ccdf_uniform = nan(num_cases, numel(x));
if run_simulation
    discard_n = max(2*cfg.CD_memory, cfg.compensation_block_length);
    cut = @(v) v(discard_n+1:end-discard_n);
    const = qammod((0:cfg.mod_order-1).', cfg.mod_order);
    mb = @(nu) exp(-nu*abs(const).^2)/sum(exp(-nu*abs(const).^2));
    H = @(p) -sum(p.*log2(p));
    nu = fzero(@(nu) H(mb(nu)) - entropy_target, [0 1]);
    p = mb(nu);
    const = const/sqrt(sum(p.*abs(const).^2));
    idx = discretize(rand(cfg.num_transmission_symbols, 1), [0; cumsum(p)]);

    modes = {const(idx), []};                % shaped, uniform (new realization each)
    ccdf_sim = {ccdf_shaped, ccdf_uniform};
    for im = 1:2
        tic;
        cfg.Tx_symbols = modes{im};
        [Rx, Tx, Rx_phi, Rx_up] = generate_received_symbols(cfg);
        e = cell(1, num_cases);
        e{1} = LO_phase_cancellation(Rx, Rx_phi, cfg) - Tx;
        e{2} = CPR(Rx, Tx, Rx_phi, cfg) - Tx;
        e{3} = timing_recovery(Rx, Rx_up, Tx, Rx_phi, cfg) - Tx;
        e{4} = full_compensation(Rx, Tx, Rx_phi, cfg) - Tx;
        for c = 1:num_cases
            e2 = cut(abs(e{c}).^2);
            ccdf_sim{im}(c, :) = mean(e2 > x, 1);
            fprintf('%-5s mode %d: mean|e|^2 / E{sigma2} = %.3f\n', cases{c}, im, mean(e2)/mean_theory(c));
        end
        fprintf('Chain %d: %.1f s\n', im, toc);
    end
    [ccdf_shaped, ccdf_uniform] = ccdf_sim{:};
end

%% Export
if save_results
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    for c = 1:num_cases
        local_write_csv(fullfile(out_dir, [cases{c} '_theory.csv']), 'PowerNorm,Compound,AWGN,GenChi2', ...
            [xn.', ccdf_compound(c, :).', ccdf_awgn(c, :).', ccdf_sigma(c, :).']);
        if run_simulation
            ok = ccdf_shaped(c, :) > 0 & ccdf_uniform(c, :) > 0;
            local_write_csv(fullfile(out_dir, [cases{c} '_simulation.csv']), 'PowerNorm,Shaped,Uniform', ...
                [xn(ok).', ccdf_shaped(c, ok).', ccdf_uniform(c, ok).']);
        end
    end
    fid = fopen(fullfile(out_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'script = Code/Paper_Figures/export_error_power_ccdf_for_paper.m\n');
    fprintf(fid, 'date = %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'system = Terrestrial, N_CD = %d, linewidth = %g Hz, R_sym = %g Bd\n', ...
        cfg.CD_memory+1, cfg.linewidth, cfg.symbol_rate);
    fprintf(fid, 'cases = LO-PC, CPR (P = 0), TR (P = 1), higher-order compensation P = %d (genie-aided, phase_based)\n', ...
        cfg.compensation_order);
    fprintf(fid, 'PowerNorm = |e_l|^2 / E{sigma2_EEPN,l} of LO-PC; means / LO-PC = %s\n', mat2str(mean_theory/mean_ref, 6));
    fprintf(fid, 'theory = compound CCDF from the exact eigenvalues (saddlepoint), AWGN = exp(-z/E{sigma2_EEPN,l})\n');
    if run_simulation
        fprintf(fid, 'simulation = full chain, %g symbols, MB-64QAM (entropy %g bit) and uniform 64QAM, rng(11)\n', ...
            cfg.num_transmission_symbols, entropy_target);
    else
        fprintf(fid, 'simulation = not run (theory only)\n');
    end
    fclose(fid);
    fprintf('Exported to %s\n', out_dir);
else
    fprintf('save_results = false: nothing written (set EEPN_ERRCCDF_SAVE=1).\n');
end

%% Local functions
function P = compound_ccdf(z, lambda, mu, cfg)
%COMPOUND_CCDF Pr{|e|^2 > z mu} = E{exp(-z mu / S)}, S generalized chi-square.
%   Integration by parts: E{exp(-x/S)} = 1 - int_0^inf F_S(s) x/s^2 exp(-x/s) ds,
%   evaluated on a logarithmic grid in s; F_S from the saddlepoint CCDF.
    s = mu*logspace(-3, log10(30), 600);
    F = zeros(size(s));
    for k = 1:numel(s)
        try
            F(k) = 1 - calculate_theoretical_ccdf(s(k), lambda, cfg);
        catch
            F(k) = double(k > numel(s)/2);   % saddlepoint failure only far in the tails
        end
    end
    F = min(max(F, 0), 1);
    P = zeros(size(z));
    for k = 1:numel(z)
        x = z(k)*mu;
        g = F.*(x./s).*exp(-x./s);           % integrand in d(log s)
        P(k) = 1 - trapz(log(s), g) - (1 - exp(-x/s(end)));   % F = 1 beyond s(end)
    end
    P(1) = 1;
end

function local_write_csv(path, header, data)
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', header);
    fclose(fid);
    writematrix(data, path, 'WriteMode', 'append');
end
