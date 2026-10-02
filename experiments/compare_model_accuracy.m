%COMPARE_MODEL_ACCURACY Accuracy of the direct-phase all-pass EEPN model
%against the classical simulation, and the parameter range where it holds.
%
%   Model (apply_eepn_allpass_model.m, ECOC26 Eq. 1-3): the EEPN system
%   after the CDC filter is a time-varying all-pass filter whose phase is
%   the LO phase walk-off itself, H_t(f) = exp(j*(phi_{t-tau_gr(f)} -
%   phi_t)) -- the same FIR/overlap-add machinery as the compensation
%   filters, but without the polynomial approximation. Classical
%   reference: generate_received_symbols -> LO_phase_cancellation, driven
%   by the identical symbols and the identical LO phase realization, so
%   model and simulation are compared pathwise, not only statistically.
%   As an additional reference the TGN power (E^2_t, calculate_EEPN_
%   distortion_power_LO_phase_cancellation) is evaluated on the same phase.
%
%   Metrics (evaluate_model_accuracy.m), d_c = y_classic - x,
%   d_m = y_model - x, e = y_model - y_classic:
%     bias_dB      10*log10(sum|d_m|^2/sum|d_c|^2)  -> mean distortion power
%     MER_dB       10*log10(sum|e|^2/sum|d_c|^2)    -> share of the classical
%                  distortion the model misses pathwise (primary scalar)
%     MER_exp_dB   absolute model error power divided by the EXPECTED LO-PC
%                  power instead of the realized one: the realized power is
%                  dominated by a few bursts, so MER_dB scatters by ~1 dB for
%                  short runs while the error power itself is stable. Used
%                  for all parameter dependencies (sweep, key parameters).
%     r_block, MER_burst_dB, MER_b trace            -> temporal tracking of
%                  the burst-like power (block power, 10 % strongest blocks)
%     bias_TGN_dB  TGN power vs. classical power (linearization limit)
%
%   Key parameters: for a fixed pulse shape, the whole chain depends on two
%   dimensionless numbers only,
%     N_CD = cfg.CD_memory = R^2*lambda^2*D*L/c0   (CD memory in symbols)
%     S    = linewidth*T_cd = linewidth*N_CD/R     (EEPN strength)
%   so the 3-parameter space (symbol rate R, accumulated dispersion D*L,
%   LO linewidth) collapses onto the (N_CD, S) plane. This is checked
%   explicitly by "collapse" cells (different R, L, linewidth, same
%   (N_CD, S)) and then used to translate the validity region back into
%   physical parameters.
%
%   Sections: A baseline, B numerical convergence (taps, block update),
%   C parameter sweep, D key-parameter extraction.
%   run_mode = 'smoke' (about 1-2 min) or 'full' (long, see plan below).

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk (.mat in Code/results/, CSV in Tex_Code/data/)? Default false: a plain run
% only computes, prints and plots. Set to true deliberately for a (re-)export.
save_results = false;

%% Run mode
run_mode = 'smoke';    % 'smoke' | 'full'

%% Baseline system (center point of all sweeps below; see configs/system_config.m)
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial'
base = system_config(system_name);          % base.snr = 1300 dB (noise-free; isolates EEPN)

%% Baseline parameters
base.mod_order = 16;                        % Modulation format
base.oversampling_factor = 2;               % Oversampling factor

base.RRC_roll_off = 0.01;                   % RRC roll-off (pulse shaping & matched filter)
base.RRC_span = 200;                        % RRC span in symbols

base.compensation_filter_taps = 60;         % Model FIR taps at the baseline (as for the compensation filters)
base.compensation_block_length = 1000;      % Block length of the overlap-add filter
base.compensation_block_overlap = 0.95;     % Block overlap ratio (hop = 50 symbols)

%% Accuracy criteria and numerical settings
crit.eval_block_length = 1000;   % Symbols per evaluation block (blockErrorPower window)
crit.mer_good_dB = -15;          % "Good" model: MER <= this (>= 97 % of the distortion reproduced)
crit.bias_good_dB = 0.2;         % ... and |power bias| <= this
crit.floor_margin = 20;          % Cell is "floor-limited" if P_c < margin*P_floor (classical chain's own error)
crit.taps_min = 60;              % Sweep taps: max(taps_min, ceil(taps_safety*sqrt(N_CD/pi)))
crit.taps_safety = 2;            % (hypothesis: the phase grid resolves LO noise up to taps/T_cd,
                                 %  the model neglects LO-phase dispersion above ~1/sqrt(pi*c))
crit.hop_min = 5;                % Sweep block update: hop = clamp(round(N_CD/plan.hop_div), hop_min, hop_max).
crit.hop_max = 50;               % The error of the quasi-static filter update grows with hop/N_CD, so a fixed hop
                                 % would mix an implementation error into the N_CD dependence (see section B).

switch run_mode
    case 'smoke'
        plan.M_base = 3;  plan.N_base = 2e5;
        plan.L_mult = [1000 2850]/2850;            % km, as multiples of the baseline L0 (former absolute grid around 2850 km)
        plan.nu_mult = [30e3 115e3 400e3]/115e3;   % Hz, as multiples of the baseline nu0 (former absolute grid around 115 kHz)
        plan.R_line = [32e9 65e9];                 % additional symbol rates at baseline L, nu
        plan.collapse_f = 0.5;                     % R' = f*R0, L' = L0/f^2, nu' = f*nu0 (same N_CD, S)
        plan.M_sweep = 2; plan.N_per_CD = 15; plan.N_min = 2e5; plan.N_max = 3e5;
        plan.hop_div = 200;
        plan.taps_list = [15 30 60 120 250];
        plan.overlap_list = [0.8 0.95 0.99];
        plan.converged_taps = 120; plan.converged_overlap = 0.99;
    case 'full'
        plan.M_base = 8;  plan.N_base = 4e5;
        plan.L_mult = [500 1000 2850 5700 11400]/2850;              % km, as multiples of the baseline L0
        plan.nu_mult = [10e3 30e3 115e3 400e3 1200e3]/115e3;        % Hz, as multiples of the baseline nu0
        plan.R_line = [32e9 65e9 260e9];
        plan.collapse_f = [0.5 2];
        plan.M_sweep = 4; plan.N_per_CD = 40; plan.N_min = 2e5; plan.N_max = 2e6;
        plan.hop_div = 1000;
        plan.taps_list = [15 30 60 120 250 500];
        plan.overlap_list = [0.5 0.8 0.95 0.99];
        plan.converged_taps = 250; plan.converged_overlap = 0.99;
    otherwise
        error('compare_model_accuracy:UnknownRunMode', 'Unknown run_mode "%s".', run_mode);
end

% The baseline is a grid point by construction (section D looks it up: ref = find(...)).
plan.L_list = plan.L_mult*base.fiber_length;       % km, at R0
plan.nu_list = plan.nu_mult*base.linewidth;        % Hz

seed_base = 1000;    % Baseline/convergence realizations: rng(seed_base + r)
seed_sweep = 5000;   % Sweep cell k, realization r: rng(seed_sweep + 100*k + r)
tic_total = tic;

%% A) Baseline: model vs. classical simulation
cfg0 = make_cfg(base, base.symbol_rate, base.fiber_length, base.linewidth, ...
    base.compensation_filter_taps, plan.N_base, [], crit);
fprintf('Baseline: N_CD = %d symbols, T_cd = %.1f ns, S = linewidth*T_cd = %.3e, discard = %d symbols\n', ...
    cfg0.CD_memory, 1e9*cfg0.CD_memory/cfg0.symbol_rate, ...
    cfg0.linewidth*cfg0.CD_memory/cfg0.symbol_rate, cfg0.discard_symbols_analysis);

% Model variants sharing each classical realization: [baseline; taps sweep;
% block-update (overlap) sweep]. Variant 1 is the baseline model.
variants = {cfg0};
variant_label = {'baseline'};
for taps = plan.taps_list
    v = cfg0; v.compensation_filter_taps = taps;
    variants{end+1} = v; %#ok<SAGROW>
    variant_label{end+1} = sprintf('taps=%d', taps); %#ok<SAGROW>
end
for ov = plan.overlap_list
    v = cfg0; v.compensation_block_overlap = ov;
    variants{end+1} = v; %#ok<SAGROW>
    variant_label{end+1} = sprintf('overlap=%.2f', ov); %#ok<SAGROW>
end
v = cfg0; v.compensation_filter_taps = plan.converged_taps; v.compensation_block_overlap = plan.converged_overlap;
variants{end+1} = v;
variant_label{end+1} = 'converged';
converged_idx = numel(variants);
num_taps_variants = numel(plan.taps_list);

[acc_all, ex0] = run_replications(cfg0, plan.M_base, seed_base, variants, crit);
acc0 = evaluate_model_accuracy(acc_all(:, 1));     % pooled baseline

fprintf('\n--- A) Baseline (taps=%d, hop=%d, M=%d realizations) ---\n', ...
    cfg0.compensation_filter_taps, ...
    cfg0.compensation_block_length - round(cfg0.compensation_block_overlap*cfg0.compensation_block_length), plan.M_base);
fprintf('Classical mean LO-PC distortion power P_c = %.3e\n', acc0.P_c);
fprintf('bias        = %+.3f dB  (allpass model)   %+.3f dB (TGN)\n', acc0.bias_dB, acc0.bias_TGN_dB);
fprintf('MER         = %.2f dB   (MER per realization: %s dB)\n', acc0.MER_dB, sprintf('%.1f ', acc0.MER_rep_dB));
fprintf('MER (burst) = %.2f dB   (10 %% strongest blocks); absolute model error power %.1f dB\n', ...
    acc0.MER_burst_dB, acc0.err_power_dB);
fprintf('r_wave      = %.4f, r_block = %.4f (TGN: %.4f), NRMSE_block = %.3f\n', ...
    acc0.r_wave, acc0.r_block, acc0.r_block_TGN, acc0.nrmse_block);
fprintf('tail bias (q99 of block power) = %+.2f dB\n', acc0.tail_bias_dB);

%% Sanity checks on the first baseline realization
discard0 = cfg0.discard_symbols_analysis;
interior = (discard0+1):(numel(ex0.Tx)-discard0);
y_zero = apply_eepn_allpass_model(ex0.Tx, zeros(size(ex0.Rx_phi)), cfg0);
assert(max(abs(y_zero(interior) - ex0.Tx(interior))) < 1e-12, ...
    'Sanity check failed: the model must return the Tx symbols for a constant LO phase.');
y_flipped = apply_eepn_allpass_model(ex0.Tx, ex0.Rx_phi, cfg0, struct('offset_sign', +1));
acc_flipped = evaluate_model_accuracy(ex0.y_c, y_flipped, ex0.Tx, discard0, crit.eval_block_length);
acc_first = acc_all{1, 1};
assert(acc_first.MER_dB < 0 && acc_first.MER_dB < acc_flipped.MER_dB - 3, ...
    ['Sanity check failed: the time-reversed sign convention is not clearly worse than the chosen one ' ...
     '(MER %.1f dB vs. %.1f dB).'], acc_first.MER_dB, acc_flipped.MER_dB);
fprintf('Sanity checks passed: identity for constant phase; sign convention MER %.1f dB vs. %.1f dB (time-reversed).\n', ...
    acc_first.MER_dB, acc_flipped.MER_dB);
if abs(acc0.bias_TGN_dB) > 1
    warning('compare_model_accuracy:TGNBias', ...
        'TGN power differs from the classical power by %.2f dB at the baseline.', acc0.bias_TGN_dB);
end

%% Figure 1: baseline power and temporal tracking
Pc_b = acc0.Pc_b; Pm_b = acc0.Pm_b; Pt_b = acc0.Pt_b; E_b = acc0.E_b;
n_blocks_rep1 = numel(acc_all{1, 1}.Pc_b);
block_time = (discard0 + ((1:n_blocks_rep1) - 0.5)*crit.eval_block_length)/1e3;   % 10^3 symbols
MER_b = E_b./Pc_b;

figure('Name', 'Baseline: power and temporal tracking');
tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
title(tl, sprintf('Allpass model vs. classical simulation: %.0f GBd, %.0f kHz, %.0f km, N_{CD}=%d, taps=%d', ...
    cfg0.symbol_rate/1e9, cfg0.linewidth/1e3, cfg0.fiber_length, cfg0.CD_memory, cfg0.compensation_filter_taps));

nexttile; hold on;
plot(block_time, acc_all{1, 1}.Pc_b, 'k-', 'LineWidth', 1.5);
plot(block_time, acc_all{1, 1}.Pm_b, 'r--', 'LineWidth', 1.5);
plot(block_time, acc_all{1, 1}.Pt_b, ':', 'Color', [0 0.45 0.74], 'LineWidth', 1.5);
xlabel('Symbol index (10^3)'); ylabel('Block distortion power');
legend({'Classical', 'Allpass model', 'TGN model'}, 'Location', 'best'); grid on;
title('Temporal evolution (realization 1)');

nexttile; hold on;
loglog(Pc_b, Pm_b, '.', 'Color', [0.85 0.1 0.1], 'MarkerSize', 8);
loglog(Pc_b, Pt_b, '.', 'Color', [0 0.45 0.74], 'MarkerSize', 8);
lim = [min([Pc_b; Pm_b; Pt_b]), max([Pc_b; Pm_b; Pt_b])];
loglog(lim, lim, 'k-', 'LineWidth', 1);
set(gca, 'XScale', 'log', 'YScale', 'log');
xlabel('Classical block power'); ylabel('Model block power');
legend({sprintf('Allpass (r=%.4f)', acc0.r_block), sprintf('TGN (r=%.4f)', acc0.r_block_TGN)}, 'Location', 'best');
grid on; title('Block-wise pairing (pooled)');

nexttile; hold on;
[v_c, ccdf_c] = empirical_ccdf(Pc_b);
[v_m, ccdf_m] = empirical_ccdf(Pm_b);
[v_t, ccdf_t] = empirical_ccdf(Pt_b);
semilogy(v_c, ccdf_c, 'k-', 'LineWidth', 2);
semilogy(v_m, ccdf_m, 'r--', 'LineWidth', 2);
semilogy(v_t, ccdf_t, ':', 'Color', [0 0.45 0.74], 'LineWidth', 2);
set(gca, 'YScale', 'log');
xlabel('Block distortion power'); ylabel('CCDF'); grid on;
legend({'Classical', 'Allpass model', 'TGN model'}, 'Location', 'best');
title(sprintf('Distribution (tail bias q99: %+.2f dB)', acc0.tail_bias_dB));

nexttile; hold on;
plot(block_time, 10*log10(acc_all{1, 1}.E_b./acc_all{1, 1}.Pc_b), 'r-', 'LineWidth', 1);
yline(crit.mer_good_dB, 'k--', 'LineWidth', 1.5);
xlabel('Symbol index (10^3)'); ylabel('Block MER (dB)'); grid on;
title('Time-resolved model error');

nexttile; hold on;
histogram(10*log10(MER_b), 30, 'FaceColor', [0.85 0.1 0.1]);
xline(crit.mer_good_dB, 'k--', 'LineWidth', 1.5);
xline(acc0.MER_dB, 'b-', 'LineWidth', 1.5);
xlabel('Block MER (dB)'); ylabel('Blocks'); grid on;
title(sprintf('MER: pooled %.1f dB, burst %.1f dB', acc0.MER_dB, acc0.MER_burst_dB));

nexttile;
loglog(Pc_b, MER_b, '.', 'Color', [0.85 0.1 0.1], 'MarkerSize', 8);
set(gca, 'XScale', 'log', 'YScale', 'log');
yline(10^(crit.mer_good_dB/10), 'k--', 'LineWidth', 1.5);
xlabel('Classical block power'); ylabel('Block MER (linear)'); grid on;
title('Does the error concentrate in bursts?');

%% B) Numerical convergence: taps of the frequency grid and block update rate
% The classical realizations are identical for all variants (paired), so
% differences are model implementation effects only. Saturation of the MER
% with the number of taps is the intrinsic model error (neglected physics),
% the part below is the implementation error of a coarse phase grid.
taps_idx = 1 + (1:num_taps_variants);
overlap_idx = num_taps_variants + 1 + (1:numel(plan.overlap_list));
conv_taps = arrayfun(@(k) variants{k}.compensation_filter_taps, taps_idx);
conv_MER = zeros(size(taps_idx)); conv_MER_std = zeros(size(taps_idx)); conv_bias = zeros(size(taps_idx));
for k = 1:numel(taps_idx)
    a = evaluate_model_accuracy(acc_all(:, taps_idx(k)));
    conv_MER(k) = a.MER_dB; conv_MER_std(k) = std(a.MER_rep_dB); conv_bias(k) = a.bias_dB;
end
conv_hop = arrayfun(@(k) round(variants{k}.compensation_block_length*(1 - variants{k}.compensation_block_overlap)), overlap_idx);
hop_MER = zeros(size(overlap_idx)); hop_MER_std = zeros(size(overlap_idx)); hop_bias = zeros(size(overlap_idx));
for k = 1:numel(overlap_idx)
    a = evaluate_model_accuracy(acc_all(:, overlap_idx(k)));
    hop_MER(k) = a.MER_dB; hop_MER_std(k) = std(a.MER_rep_dB); hop_bias(k) = a.bias_dB;
end
acc_conv = evaluate_model_accuracy(acc_all(:, converged_idx));
taps_hypothesis = sqrt(cfg0.CD_memory/pi);

fprintf('\n--- B) Numerical convergence at the baseline ---\n');
fprintf('Converged realization (taps=%d, hop=%d): MER = %.2f dB (+/- %.2f), bias = %+.3f dB -> intrinsic model error\n', ...
    plan.converged_taps, round(cfg0.compensation_block_length*(1 - plan.converged_overlap)), ...
    acc_conv.MER_dB, std(acc_conv.MER_rep_dB), acc_conv.bias_dB);
fprintf('Hypothesis: taps >= sqrt(N_CD/pi) = %.1f resolve the LO phase noise up to ~1/sqrt(pi*c)\n', taps_hypothesis);
for k = 1:numel(taps_idx)
    fprintf('taps = %4d (grid Nyquist nu_grid = %6.2f GHz): MER = %6.2f dB (+/- %.2f), bias = %+.3f dB\n', ...
        conv_taps(k), conv_taps(k)*cfg0.symbol_rate/cfg0.CD_memory/1e9, conv_MER(k), conv_MER_std(k), conv_bias(k));
end
for k = 1:numel(overlap_idx)
    fprintf('hop  = %4d symbols: MER = %6.2f dB (+/- %.2f), bias = %+.3f dB\n', ...
        conv_hop(k), hop_MER(k), hop_MER_std(k), hop_bias(k));
end

figure('Name', 'Numerical convergence');
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; hold on;
errorbar(conv_taps, conv_MER, conv_MER_std, 'o-', 'LineWidth', 1.5);
xline(taps_hypothesis, 'k--', 'LineWidth', 1.5);
yline(crit.mer_good_dB, 'r--', 'LineWidth', 1.5);
yline(acc_conv.MER_dB, 'g-', 'LineWidth', 1.5);
set(gca, 'XScale', 'log');
xlabel('Filter taps (one-sided)'); ylabel('MER (dB)'); grid on;
legend({'MER (\pm1 std over realizations)', '\surd(N_{CD}/\pi)', 'Criterion', 'Converged (taps and hop)'}, 'Location', 'best');
title('Phase grid resolution (hop 50)');
nexttile; hold on;
errorbar(conv_hop, hop_MER, hop_MER_std, 's-', 'LineWidth', 1.5);
yline(crit.mer_good_dB, 'r--', 'LineWidth', 1.5);
yline(acc_conv.MER_dB, 'g-', 'LineWidth', 1.5);
set(gca, 'XScale', 'log');
xlabel('Block update hop (symbols)'); ylabel('MER (dB)'); grid on;
title('Quasi-static filter update (taps 60)');

%% C) Parameter sweep: R, D*L (fiber length), LO linewidth
% Cells: 'grid' = (L x linewidth) at the baseline symbol rate; 'Rline' =
% other symbol rates at baseline L, linewidth; 'collapse' = cells with the
% baseline (N_CD, S) but different R, L, linewidth. Taps and hop follow the
% resolution rules of make_cfg (crit, plan), so that the physical model
% error is measured rather than the implementation error.
R0 = base.symbol_rate; L0 = base.fiber_length; nu0 = base.linewidth;
cases = struct('R', {}, 'L', {}, 'nu', {}, 'tag', {});
for L = plan.L_list
    for nu = plan.nu_list
        cases(end+1) = struct('R', R0, 'L', L, 'nu', nu, 'tag', 'grid'); %#ok<SAGROW>
    end
end
for R = plan.R_line
    cases(end+1) = struct('R', R, 'L', L0, 'nu', nu0, 'tag', 'Rline'); %#ok<SAGROW>
end
for f = plan.collapse_f
    cases(end+1) = struct('R', f*R0, 'L', L0/f^2, 'nu', f*nu0, 'tag', 'collapse'); %#ok<SAGROW>
end
num_cells = numel(cases);
cells = repmat(struct('R', [], 'L', [], 'nu', [], 'tag', '', 'N', [], 'taps', [], 'N_CD', [], 'S', [], ...
    'P_floor', [], 'P_c', [], 'P_c_expected', [], 'MER_dB', [], 'MER_std_dB', [], 'MER_exp_dB', [], 'err_dB', [], ...
    'bias_dB', [], 'r_wave', [], 'r_block', [], ...
    'MER_burst_dB', [], 'tail_bias_dB', [], 'bias_TGN_dB', [], 'nu_grid', []), 1, num_cells);

fprintf('\n--- C) Parameter sweep (%d cells, M=%d realizations each) ---\n', num_cells, plan.M_sweep);
for k = 1:num_cells
    c = cases(k);
    cfg_k = make_cfg(base, c.R, c.L, c.nu, [], NaN, plan, crit);
    [acc_k, ~] = run_replications(cfg_k, plan.M_sweep, seed_sweep + 100*k, {cfg_k}, crit);
    a = evaluate_model_accuracy(acc_k(:, 1));
    P_floor = classical_floor(cfg_k, seed_sweep + 100*k + 1, crit);

    cells(k).R = c.R; cells(k).L = c.L; cells(k).nu = c.nu; cells(k).tag = c.tag;
    cells(k).N = cfg_k.num_transmission_symbols; cells(k).taps = cfg_k.compensation_filter_taps;
    cells(k).N_CD = cfg_k.CD_memory; cells(k).S = c.nu*cfg_k.CD_memory/c.R;
    cells(k).P_floor = P_floor; cells(k).P_c = a.P_c;
    cells(k).MER_dB = a.MER_dB; cells(k).MER_std_dB = std(a.MER_rep_dB); cells(k).err_dB = a.err_power_dB;
    % MER_dB divides by the realized (heavy-tailed, burst-dependent) distortion
    % power of only a few independent bursts; MER_exp_dB divides the absolute
    % model error power by the expected LO-PC power instead and is much less
    % noisy -- it is used for all parameter dependencies below.
    cells(k).P_c_expected = expected_lopc_power(cfg_k);
    cells(k).MER_exp_dB = a.err_power_dB - 10*log10(cells(k).P_c_expected);
    cells(k).bias_dB = a.bias_dB; cells(k).r_wave = a.r_wave; cells(k).r_block = a.r_block;
    cells(k).MER_burst_dB = a.MER_burst_dB; cells(k).tail_bias_dB = a.tail_bias_dB;
    cells(k).bias_TGN_dB = a.bias_TGN_dB;
    cells(k).nu_grid = cells(k).taps*c.R/cells(k).N_CD;   % Nyquist of the LO phase grid, taps/T_cd (Hz)
    hop_k = round(cfg_k.compensation_block_length*(1 - cfg_k.compensation_block_overlap));
    fprintf('[%2d/%2d] %-8s R=%5.0f GBd L=%6.0f km nu=%7.0f kHz | N_CD=%6d S=%.2e taps=%3d hop=%2d N=%.1e | P_c=%.2e (exp. %.2e, floor %.1e) MER=%6.2f dB MER_exp=%6.2f dB (abs. %6.1f dB) bias=%+.3f dB TGN %+.3f dB r_block=%.4f\n', ...
        k, num_cells, c.tag, c.R/1e9, c.L, c.nu/1e3, cells(k).N_CD, cells(k).S, cells(k).taps, hop_k, cells(k).N, ...
        a.P_c, cells(k).P_c_expected, P_floor, a.MER_dB, cells(k).MER_exp_dB, a.err_power_dB, a.bias_dB, a.bias_TGN_dB, a.r_block);
end

T = struct2table(cells);
T.floor_limited = T.P_c < crit.floor_margin*T.P_floor;
T.good = T.MER_exp_dB <= crit.mer_good_dB & abs(T.bias_dB) <= crit.bias_good_dB & ~T.floor_limited;
if any(T.floor_limited)
    fprintf('Floor-limited cells (P_c < %d*P_floor, excluded from the key-parameter fit): %s\n', ...
        crit.floor_margin, mat2str(find(T.floor_limited).'));
end

% Collapse check against the baseline grid cell (same N_CD and S).
ref = find(strcmp(T.tag, 'grid') & T.R == R0 & T.L == L0 & T.nu == nu0, 1);
collapse_idx = find(strcmp(T.tag, 'collapse'));
if ~isempty(ref) && ~isempty(collapse_idx)
    fprintf('\nCollapse check vs. baseline cell %d (N_CD=%d, S=%.3e): abs. error %.2f dB, MER_exp=%.2f dB, MER=%.2f +/- %.2f dB\n', ...
        ref, T.N_CD(ref), T.S(ref), T.err_dB(ref), T.MER_exp_dB(ref), T.MER_dB(ref), T.MER_std_dB(ref));
    for k = collapse_idx.'
        fprintf('  R=%5.1f GBd, L=%7.0f km, nu=%7.1f kHz: N_CD=%d, S=%.3e -> abs. error %.2f dB (delta %+.2f), MER_exp %.2f dB (delta %+.2f), MER %.2f dB (delta %+.2f), bias %+.3f dB\n', ...
            T.R(k)/1e9, T.L(k), T.nu(k)/1e3, T.N_CD(k), T.S(k), T.err_dB(k), T.err_dB(k) - T.err_dB(ref), ...
            T.MER_exp_dB(k), T.MER_exp_dB(k) - T.MER_exp_dB(ref), T.MER_dB(k), T.MER_dB(k) - T.MER_dB(ref), T.bias_dB(k));
    end
end

% Heatmaps over the (L x linewidth) grid at the baseline symbol rate
is_grid = strcmp(T.tag, 'grid');
grid_T = T(is_grid, :);
num_L = numel(plan.L_list); num_nu = numel(plan.nu_list);
to_matrix = @(name) reshape(grid_T.(name), num_nu, num_L);
maps = {to_matrix('MER_exp_dB'), 'MER, normalized by expected power (dB)', crit.mer_good_dB, '%.1f'; ...
        to_matrix('bias_dB'), 'Power bias, allpass (dB)', crit.bias_good_dB, '%+.3f'; ...
        to_matrix('MER_burst_dB'), 'MER, 10 % strongest blocks (dB)', crit.mer_good_dB, '%.1f'; ...
        to_matrix('bias_TGN_dB'), 'Power bias, TGN (dB)', crit.bias_good_dB, '%+.3f'};
x_labels = arrayfun(@(l, n) sprintf('%.0f km (N_{CD}=%d)', l, n), plan.L_list, grid_T.N_CD(1:num_nu:end).', 'UniformOutput', false);
y_labels = arrayfun(@(n) sprintf('%.0f kHz', n/1e3), plan.nu_list, 'UniformOutput', false);

figure('Name', 'Sweep: model accuracy maps');
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
title(tl, sprintf('Model accuracy at %.0f GBd (taps per cell: max(%d, %g*sqrt(N_{CD}/\\pi)))', R0/1e9, crit.taps_min, crit.taps_safety));
for k = 1:size(maps, 1)
    nexttile;
    Z = maps{k, 1};
    imagesc(Z); axis xy; colorbar;
    set(gca, 'XTick', 1:num_L, 'XTickLabel', x_labels, 'YTick', 1:num_nu, 'YTickLabel', y_labels);
    xlabel('Fiber length'); ylabel('LO linewidth');
    for i = 1:num_nu
        for j = 1:num_L
            text(j, i, sprintf(maps{k, 4}, Z(i, j)), 'HorizontalAlignment', 'center', 'Color', 'w', 'FontWeight', 'bold');
        end
    end
    if min(size(Z)) >= 3 && ~all(isnan(Z(:)))
        hold on; contour(1:num_L, 1:num_nu, Z, [maps{k, 3} maps{k, 3}], 'k-', 'LineWidth', 2);
    end
    title(maps{k, 2});
end

%% D) Key-parameter extraction
valid = isfinite(T.MER_exp_dB) & ~T.floor_limited;
fprintf('\n--- D) Key parameters (%d of %d cells usable) ---\n', nnz(valid), num_cells);
fit_available = nnz(valid) >= 4;
if fit_available
    y = T.MER_exp_dB(valid);
    candidates = {'S = nu*T_cd', T.S; 'N_CD', T.N_CD; 'nu/R', T.nu./T.R; 'R', T.R; 'L (fiber length)', T.L; 'nu (linewidth)', T.nu};
    fprintf('Single-parameter fits MER_exp_dB = a + b*log10(candidate):\n');
    for k = 1:size(candidates, 1)
        A = [ones(nnz(valid), 1), log10(candidates{k, 2}(valid))];
        beta = A\y;
        fprintf('  %-18s b = %+7.2f dB/decade, R^2 = %.3f\n', candidates{k, 1}, beta(2), fit_r2(A, beta, y));
    end
    A2 = [ones(nnz(valid), 1), log10(T.S(valid)), log10(T.N_CD(valid))];
    beta2 = A2\y;
    r2_2 = fit_r2(A2, beta2, y);
    fprintf('Two-parameter fit MER_exp_dB = %.2f %+.2f*log10(S) %+.2f*log10(N_CD), R^2 = %.3f\n', beta2(1), beta2(2), beta2(3), r2_2);
    fprintf('  Hypothesis: MER ~ N_CD^-1/2 (i.e. -5 dB/decade of N_CD), independent of S.\n');
    if r2_2 < 0.8
        warning('compare_model_accuracy:PoorFit', ...
            'The log-linear (S, N_CD) fit explains only R^2=%.2f; treat the extrapolated maps as indicative.', r2_2);
    end
    predict_MER = @(R, L, nu) beta2(1) + beta2(2)*log10(nu.*cd_memory_of(base, R, L)./R) ...
        + beta2(3)*log10(cd_memory_of(base, R, L));
    if ~isempty(ref)
        fprintf('Baseline prediction: %.2f dB (simulated %.2f dB)\n', predict_MER(R0, L0, nu0), T.MER_exp_dB(ref));
    end

    % Validity boundary N_CD,min at the tested S range (hypothesis: MER is dominated by N_CD)
    if abs(beta2(3)) > 0.5
        S_mid = median(T.S(valid));
        N_min_est = 10^((crit.mer_good_dB - beta2(1) - beta2(2)*log10(S_mid))/beta2(3));
        fprintf('Estimated N_CD needed for MER <= %.0f dB at S = %.2e: %.0f symbols (symbol rate %.0f GBd at L = %.0f km)\n', ...
            crit.mer_good_dB, S_mid, N_min_est, ...
            1e-9*R0*sqrt(N_min_est/cd_memory_of(base, R0, L0)), L0);
        if N_min_est < min(T.N_CD) || N_min_est > max(T.N_CD)
            fprintf('  (outside the tested N_CD range %d..%d: extrapolation, not a measured validity limit)\n', ...
                min(T.N_CD), max(T.N_CD));
        end
    end
end

figure('Name', 'Key parameters');
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
title(tl, 'Collapse onto the two dimensionless parameters N_{CD} and S');
nexttile; hold on;
for k = 1:num_cells
    scatter(T.S(k), T.MER_exp_dB(k), 70, log10(T.N_CD(k)), tag_marker(T.tag{k}), 'filled', 'MarkerEdgeColor', 'k');
end
yline(crit.mer_good_dB, 'r--', 'LineWidth', 1.5);
set(gca, 'XScale', 'log'); cb = colorbar; cb.Label.String = 'log_{10} N_{CD}';
xlabel('S = linewidth \cdot T_{cd}'); ylabel('MER_{exp} (dB)'); grid on;
title('MER vs. EEPN strength (circle: grid, triangle: R-line, square: collapse)');
nexttile; hold on;
for k = 1:num_cells
    scatter(T.N_CD(k), T.MER_exp_dB(k), 70, log10(T.S(k)), tag_marker(T.tag{k}), 'filled', 'MarkerEdgeColor', 'k');
end
yline(crit.mer_good_dB, 'r--', 'LineWidth', 1.5);
if fit_available
    n_axis = logspace(log10(min(T.N_CD)), log10(max(T.N_CD)), 50);
    plot(n_axis, beta2(1) + beta2(2)*log10(median(T.S(valid))) + beta2(3)*log10(n_axis), 'k-', 'LineWidth', 1.5);
end
set(gca, 'XScale', 'log'); cb = colorbar; cb.Label.String = 'log_{10} S';
xlabel('N_{CD} (CD memory in symbols)'); ylabel('MER_{exp} (dB)'); grid on;
title('MER vs. CD memory (line: two-parameter fit at median S)');

if fit_available
    R_axis = logspace(log10(25e9), log10(400e9), 60);
    L_axis = logspace(log10(300), log10(20000), 60);
    nu_axis = logspace(log10(10e3), log10(3e6), 60);
    [RR, LL] = meshgrid(R_axis, L_axis);
    [RR2, NN2] = meshgrid(R_axis, nu_axis);

    % Show the fit only where it is interpolated: within a factor 3 of the
    % tested N_CD and S range (white elsewhere).
    span = 3;
    inside = @(R, L, nu) cd_memory_of(base, R, L) >= min(T.N_CD)/span & cd_memory_of(base, R, L) <= max(T.N_CD)*span ...
        & nu.*cd_memory_of(base, R, L)./R >= min(T.S)/span & nu.*cd_memory_of(base, R, L)./R <= max(T.S)*span;
    map1 = predict_MER(RR, LL, nu0); map1(~inside(RR, LL, nu0*ones(size(RR)))) = NaN;
    map2 = predict_MER(RR2, L0, NN2); map2(~inside(RR2, L0*ones(size(RR2)), NN2)) = NaN;

    figure('Name', 'Validity map (fit-based)');
    tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
    title(tl, sprintf('Predicted MER (dB) from the (S, N_{CD}) fit, R^2=%.2f; thick line: %.0f dB; white: outside %gx of the tested range', ...
        r2_2, crit.mer_good_dB, span));
    nexttile; hold on;
    contourf(RR/1e9, LL, map1, 12, 'LineColor', 'none'); colorbar;
    contour(RR/1e9, LL, map1, [crit.mer_good_dB crit.mer_good_dB], 'k-', 'LineWidth', 3);
    sel = T.nu == nu0;
    scatter(T.R(sel & T.good)/1e9, T.L(sel & T.good), 70, 'g', 'filled', 'MarkerEdgeColor', 'k');
    scatter(T.R(sel & ~T.good)/1e9, T.L(sel & ~T.good), 70, 'r', 'x', 'LineWidth', 2);
    set(gca, 'XScale', 'log', 'YScale', 'log');
    xlabel('Symbol rate (GBd)'); ylabel('Fiber length (km)'); title(sprintf('Linewidth %.0f kHz (green: simulated good, red x: not good)', nu0/1e3));
    nexttile; hold on;
    contourf(RR2/1e9, NN2/1e3, map2, 12, 'LineColor', 'none'); colorbar;
    contour(RR2/1e9, NN2/1e3, map2, [crit.mer_good_dB crit.mer_good_dB], 'k-', 'LineWidth', 3);
    sel = T.L == L0;
    scatter(T.R(sel & T.good)/1e9, T.nu(sel & T.good)/1e3, 70, 'g', 'filled', 'MarkerEdgeColor', 'k');
    scatter(T.R(sel & ~T.good)/1e9, T.nu(sel & ~T.good)/1e3, 70, 'r', 'x', 'LineWidth', 2);
    set(gca, 'XScale', 'log', 'YScale', 'log');
    xlabel('Symbol rate (GBd)'); ylabel('LO linewidth (kHz)'); title(sprintf('Fiber length %.0f km', L0));
end

fprintf('\n%d of %d sweep cells satisfy MER <= %.0f dB and |bias| <= %.1f dB.\n', ...
    nnz(T.good), num_cells, crit.mer_good_dB, crit.bias_good_dB);

%% Save results (configuration, seeds, MATLAB version, metrics)
if save_results
    results_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
    if ~exist(results_dir, 'dir')
        mkdir(results_dir);
    end
    results.run_mode = run_mode; results.base = base; results.crit = crit; results.plan = plan;
    results.seed_base = seed_base; results.seed_sweep = seed_sweep;
    results.matlab_version = version(); results.baseline = rmfield(acc0, {'Pc_b', 'Pm_b', 'E_b', 'Pt_b'});
    results.convergence = struct('taps', conv_taps, 'MER_dB', conv_MER, 'MER_std_dB', conv_MER_std, 'bias_dB', conv_bias, ...
        'hop', conv_hop, 'hop_MER_dB', hop_MER, 'hop_MER_std_dB', hop_MER_std, 'hop_bias_dB', hop_bias);
    results.sweep = T;
    results_file = fullfile(results_dir, sprintf('compare_model_accuracy_%s_%s_%s.mat', run_mode, system_name, char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
    save(results_file, 'results');
    fprintf('Saved %s (total %.0f s).\n', results_file, toc(tic_total));
else
    fprintf('save_results = false: nothing written to disk (set save_results = true at the top of the script to export).\n');
end

%% Local functions
function cfg = make_cfg(base, R, L, nu, taps, N, plan, crit)
%MAKE_CFG Fully initialized cfg for one parameter cell. taps = [] selects
%the sweep rules max(taps_min, ceil(taps_safety*sqrt(N_CD/pi))) for the
%filter taps and clamp(round(N_CD/hop_div), hop_min, hop_max) for the block
%update hop; N = NaN the sequence length rule clamp(N_per_CD*N_CD, N_min,
%N_max) (both rules need plan).
    cfg = base;
    cfg.symbol_rate = R; cfg.fiber_length = L; cfg.linewidth = nu;
    if isnan(N)
        cfg.num_transmission_symbols = 2e5;
    else
        cfg.num_transmission_symbols = N;
    end
    if ~isempty(taps)
        cfg.compensation_filter_taps = taps;
    end
    cfg = init_parameter(cfg);
    if isempty(taps)
        cfg.compensation_filter_taps = max(crit.taps_min, ceil(crit.taps_safety*sqrt(cfg.CD_memory/pi)));
        hop = min(crit.hop_max, max(crit.hop_min, round(cfg.CD_memory/plan.hop_div)));
        cfg.compensation_block_overlap = 1 - hop/cfg.compensation_block_length;
    end
    if isnan(N)
        N_cell = min(plan.N_max, max(plan.N_min, plan.N_per_CD*cfg.CD_memory));
        cfg.num_transmission_symbols = 2*round(N_cell/2);
        cfg = init_parameter(cfg);
    end
    % The all-pass filter leaves the first/last block half empty, so the
    % analysis must skip at least one block in addition to the CD edge effects.
    cfg.discard_symbols_analysis = max(2*cfg.CD_memory, cfg.compensation_block_length);
end

function N_CD = cd_memory_of(base, R, L)
%CD_MEMORY_OF CD memory in symbols as in init_parameter.m (nearest even
%number to D_cd*L*lambda^2/c_0*R^2), vectorized over R and L.
    ref = base;
    ref.num_transmission_symbols = 2;
    ref = init_parameter(ref);      % only for lambda and c_0
    N_CD = 2*round(base.D_cd.*L.*ref.lambda^2./ref.c_0.*R.^2/2);
end

function marker = tag_marker(tag)
%TAG_MARKER Scatter marker per sweep-cell family.
    switch tag
        case 'grid'
            marker = 'o';
        case 'Rline'
            marker = '^';
        otherwise
            marker = 's';
    end
end

function [acc, ex] = run_replications(cfg, M, seed_offset, model_cfgs, crit)
%RUN_REPLICATIONS M independent realizations of the classical chain
%(seed_offset + r); the LO-PC'd classical output is compared with every
%model variant in model_cfgs (cell array of cfg structs that differ from
%cfg only in the model realization: taps, block overlap). acc is an
%M-by-numel(model_cfgs) cell array of evaluate_model_accuracy results; ex
%holds the traces of the first realization and the first variant.
    acc = cell(M, numel(model_cfgs));
    for r = 1:M
        rng(seed_offset + r);
        [Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);
        y_c = LO_phase_cancellation(Rx_symbols, Rx_phi, cfg);
        tgn_power = calculate_EEPN_distortion_power_LO_phase_cancellation(Rx_phi, cfg);
        for v = 1:numel(model_cfgs)
            y_m = apply_eepn_allpass_model(Tx_symbols, Rx_phi, model_cfgs{v});
            acc{r, v} = evaluate_model_accuracy(y_c, y_m, Tx_symbols, cfg.discard_symbols_analysis, ...
                crit.eval_block_length, tgn_power);
        end
        if r == 1
            ex.Tx = Tx_symbols; ex.Rx_phi = Rx_phi; ex.y_c = y_c;
        end
    end
end

function P_floor = classical_floor(cfg, seed, crit)
%CLASSICAL_FLOOR Distortion power of the classical chain itself (RRC
%truncation, band edge) without LO phase noise, after LO-PC. Cells whose
%EEPN power is not far above this cannot resolve the model error.
    cfg.linewidth = 0;
    cfg = init_parameter(cfg);
    rng(seed);
    [Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);
    y = LO_phase_cancellation(Rx_symbols, Rx_phi, cfg);
    idx = (cfg.discard_symbols_analysis+1):(numel(Tx_symbols)-cfg.discard_symbols_analysis);
    idx = idx(1:floor(numel(idx)/crit.eval_block_length)*crit.eval_block_length);
    P_floor = mean(abs(y(idx) - Tx_symbols(idx)).^2);
end

function P = expected_lopc_power(cfg)
%EXPECTED_LOPC_POWER Expected LO-PC distortion power theta^2 (interior). A
%Wiener phase with symbol-rate step variance sigma2 = 2*pi*linewidth/R has
%E|phi_{k+n}-phi_k|^2 = sigma2*|n|; averaged over the CD window n=-half..half
%(as in calculate_EEPN_distortion_power_LO_phase_cancellation) this gives
%sigma2*half*(half+1)/(2*half+1) ~ (pi/2)*S. It ignores the |e^{j*theta}-1|^2
%saturation (TGN linearization), which lowers the realized power by a few
%tenths of a dB only for S of the order of 0.1.
    half = ceil(cfg.CD_memory/2);
    sigma2 = 2*pi*cfg.linewidth/cfg.symbol_rate;
    P = sigma2*half*(half + 1)/(2*half + 1);
end

function [v, ccdf] = empirical_ccdf(x)
%EMPIRICAL_CCDF P(X > v) at the sorted sample values (last point dropped).
    v = sort(x(:));
    n = numel(v);
    ccdf = (n - (1:n).')/n;
    v = v(1:end-1); ccdf = ccdf(1:end-1);
end

function r2 = fit_r2(A, beta, y)
    r2 = 1 - sum((y - A*beta).^2)/sum((y - mean(y)).^2);
end
