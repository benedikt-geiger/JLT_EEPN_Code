%COMPARE_MODEL_ACCURACY_MAP Model error over the (N_CD, S) plane, plus
%lookup charts to translate N_CD and S into physical parameters.
%
%   The chain depends only on N_CD = cfg.CD_memory and S = linewidth*N_CD/R
%   (verified by the collapse cells in compare_model_accuracy.m), so the
%   plane is simulated directly at the baseline symbol rate: N_CD is set via
%   the fiber length, S via the linewidth. Maps (both in dB):
%     MER_exp  = 10*log10( mean|e|^2 / expected LO-PC power ), relative error
%     |e|^2    = 10*log10( mean|y_model - y_classic|^2 ),       absolute error
%   with e = y_model - y_classic (all-pass model with LO-PC vs. classical).
%   Taps and block-update hop follow the sweep rules of compare_model_
%   accuracy.m (taps = max(60, 2*sqrt(N_CD/pi)), hop = N_CD/hop_div in
%   [5, 50]), i.e. the numerical realization is scaled with N_CD.
%   Figure 2 gives three analytic charts: N_CD(R, D*L), D*L(D, L), S(nu, T_cd).
%   run_mode = 'smoke' (about 2 min) | 'full' (long: ask before running).

clear; close all;
addpath('..'); addpath('../configs');

run_mode = 'smoke';

system_name = 'Terrestrial';   % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
% Only symbol_rate, D_cd and snr of the config matter here: fiber_length and
% linewidth are overwritten per cell below (they follow from N_CD and S).
base = system_config(system_name);
base.mod_order = 16; base.oversampling_factor = 2;
base.RRC_roll_off = 0.01; base.RRC_span = 200;
base.num_transmission_symbols = 2e5;
base.compensation_filter_taps = 60; base.compensation_block_length = 1000;
base.compensation_block_overlap = 0.95;

crit.mer_good_dB = -15;
switch run_mode
    case 'smoke'
        N_CD_list = [300 3000 30000 100000]; S_list = [1e-3 1e-2 1e-1 1];
        M = 1; hop_div = 200; N_per_CD = 12; N_max = 1.5e6;
    case 'full'
        N_CD_list = round(logspace(2, 5, 10)); S_list = logspace(-3, 0.3, 8);
        M = 3; hop_div = 1000; N_per_CD = 15; N_max = 2e6;
    otherwise
        error('compare_model_accuracy_map:UnknownRunMode', 'Unknown run_mode "%s".', run_mode);
end
seed = 7000;

% Physically reachable region for the requested limits (symbol rate <= 1 TBd,
% D <= 30 ps/(nm km), L <= 10000 km, linewidth <= 1 MHz):
% N_CD = R^2*lambda^2*DL/c0, S = nu*N_CD/R. For a given N_CD the smallest R
% needs the largest DL, so S <= nu_max*N_CD/R_min(N_CD) = s_coef*sqrt(N_CD).
lim.R_max = 1e12; lim.D_max = 30e-12/1e-9; lim.L_max = 1e4; lim.nu_max = 1e6;
lambda0 = 1.55e-6; c00 = 3e8;
k_cd = lambda0^2/c00*lim.D_max*lim.L_max;           % N_CD = k_cd*R^2 at maximum D*L
s_coef = lim.nu_max*sqrt(k_cd);                     % S_max(N_CD) = s_coef*sqrt(N_CD)
fprintf('Reachable: N_CD up to %.2e, S <= %.2e*sqrt(N_CD) (S up to %.2f)\n', ...
    k_cd*lim.R_max^2, s_coef, s_coef*sqrt(k_cd*lim.R_max^2));

% The named systems of configs/system_config.m, marked in the figures below.
sys_info = system_config('list');
sys_info(strcmp({sys_info.name}, 'legacy_2850km')) = [];

%% Simulation on the (N_CD, S) grid
nN = numel(N_CD_list); nS = numel(S_list);
err_dB = nan(nS, nN); MER_exp_dB = nan(nS, nN); bias_dB = nan(nS, nN); N_CD_act = nan(1, nN);
tic_all = tic;
for i = 1:nN
    for j = 1:nS
        if S_list(j) > 1.3*s_coef*sqrt(N_CD_list(i))
            fprintf('N_CD=%6d S=%.2e: outside the reachable region, skipped\n', N_CD_list(i), S_list(j));
            N_CD_act(i) = N_CD_list(i);
            continue
        end
        cfg = base;
        cfg.symbol_rate = base.symbol_rate;
        cfg.num_transmission_symbols = 2e5;
        cfg = init_parameter(cfg);
        per_km = cfg.CD_memory/cfg.fiber_length;                 % N_CD per km at this symbol rate
        cfg.fiber_length = N_CD_list(i)/per_km;
        cfg = init_parameter(cfg);
        N_CD = cfg.CD_memory;
        cfg.linewidth = S_list(j)*cfg.symbol_rate/N_CD;          % S = linewidth*N_CD/R
        N_cell = min(N_max, max(2e5, N_per_CD*N_CD));
        cfg.num_transmission_symbols = 2*round(N_cell/2);
        cfg = init_parameter(cfg);
        cfg.compensation_filter_taps = max(60, ceil(2*sqrt(N_CD/pi)));
        hop = min(50, max(5, round(N_CD/hop_div)));
        cfg.compensation_block_overlap = 1 - hop/cfg.compensation_block_length;
        % The FIR (2*taps+1 coefficients) must fit well inside one block.
        cfg.compensation_block_length = max(1000, 4*(2*cfg.compensation_filter_taps + 1));
        cfg.compensation_block_overlap = 1 - hop/cfg.compensation_block_length;
        cfg.discard_symbols_analysis = max(2*N_CD, cfg.compensation_block_length);

        sum_e2 = 0; sum_dc2 = 0; sum_dm2 = 0; n_tot = 0;
        for r = 1:M
            rng(seed + 100*(i-1)*nS + 10*(j-1) + r);
            [Rx, Tx, phi] = generate_received_symbols(cfg);
            y_c = LO_phase_cancellation(Rx, phi, cfg);
            y_m = apply_eepn_allpass_model(Tx, phi, cfg);
            idx = (cfg.discard_symbols_analysis+1):(numel(Tx)-cfg.discard_symbols_analysis);
            sum_e2 = sum_e2 + sum(abs(y_m(idx) - y_c(idx)).^2);
            sum_dc2 = sum_dc2 + sum(abs(y_c(idx) - Tx(idx)).^2);
            sum_dm2 = sum_dm2 + sum(abs(y_m(idx) - Tx(idx)).^2);
            n_tot = n_tot + numel(idx);
        end
        half = ceil(N_CD/2);
        P_expected = 2*pi*cfg.linewidth/cfg.symbol_rate*half*(half+1)/(2*half+1);
        err_dB(j, i) = 10*log10(sum_e2/n_tot);
        MER_exp_dB(j, i) = err_dB(j, i) - 10*log10(P_expected);
        bias_dB(j, i) = 10*log10(sum_dm2/sum_dc2);
        N_CD_act(i) = N_CD;
        fprintf('N_CD=%6d S=%.2e (nu=%.3g Hz, taps=%d, hop=%d, N=%.1e): |e|^2=%7.1f dB, MER_exp=%6.2f dB, bias=%+.3f dB [%.0fs]\n', ...
            N_CD, S_list(j), cfg.linewidth, cfg.compensation_filter_taps, hop, cfg.num_transmission_symbols, ...
            err_dB(j, i), MER_exp_dB(j, i), bias_dB(j, i), toc(tic_all));
    end
end

%% Figure 1: maps over (N_CD, S)
[NN, SS] = meshgrid(N_CD_act, S_list);
figure('Name', 'Model error map (N_CD, S)');
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
title(tl, sprintf('All-pass model vs. classical simulation (%.0f GBd grid, %s run, M=%d)', base.symbol_rate/1e9, run_mode, M));
maps = {MER_exp_dB, 'Model error MER_{exp} (dB)'; err_dB, 'Absolute error 10log_{10}\langle|e|^2\rangle (dB)'};
for k = 1:2
    nexttile; hold on;
    Z = maps{k, 1};
    ok = ~isnan(Z);
    scatter(NN(ok), SS(ok), 90, Z(ok), 'filled', 'MarkerEdgeColor', 'k'); colorbar;
    n_axis = logspace(log10(min(N_CD_list)), log10(max(N_CD_list)), 100);
    plot(n_axis, s_coef*sqrt(n_axis), 'r--', 'LineWidth', 2);
    for a = 1:nS
        for b = 1:nN
            if ok(a, b)
                text(NN(a, b)*1.08, SS(a, b), sprintf('%.1f', Z(a, b)), 'HorizontalAlignment', 'left', 'FontWeight', 'bold');
            end
        end
    end
    plot([sys_info.N_CD], [sys_info.S], 'p', 'MarkerSize', 14, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'k');
    text([sys_info.N_CD]*1.1, [sys_info.S]*1.25, {sys_info.name}, 'Interpreter', 'none', 'FontWeight', 'bold');
    set(gca, 'XScale', 'log', 'YScale', 'log');
    xlabel('N_{CD} (CD memory in symbols)'); ylabel('S = linewidth \cdot T_{cd}'); title(maps{k, 2});
    if k == 1, legend('Simulated cells', 'Reachable limit (R<=1 TBd, D<=30, L<=10^4 km, \nu<=1 MHz)', 'Named systems (system\_config)', 'Location', 'southeast'); end
end

%% Figure 2: lookup charts (analytic)
c0 = 3e8; lambda = 1.55e-6;      % as in init_parameter.m
figure('Name', 'Lookup charts');
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');

% (a) N_CD over symbol rate and accumulated dispersion: N_CD = R^2*lambda^2*DL/c0
R_axis = logspace(log10(10e9), log10(1e12), 120);
DL_axis = logspace(0, log10(300), 120);                       % ns/nm
[RR, DD] = meshgrid(R_axis, DL_axis);
N_CD_map = RR.^2 .* lambda^2 .* (DD*1e-9/1e-9) ./ c0;  % DL in s/m equals ns/nm numerically
nexttile;
contour_lookup(RR/1e9, DD, N_CD_map, [10 30 100 300 1e3 3e3 1e4 3e4 1e5]);
hold on; plot(base.symbol_rate/1e9*ones(size(sys_info)), [sys_info.D_F_ns_per_nm], 'p', 'MarkerSize', 12, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'k');
text(base.symbol_rate/1e9*1.05*ones(size(sys_info)), [sys_info.D_F_ns_per_nm], {sys_info.name}, 'Interpreter', 'none', 'FontWeight', 'bold');
xlabel('Symbol rate R (GBd)'); ylabel('Accumulated dispersion D\cdot L (ns/nm)'); title('N_{CD} (symbols)');

% (b) accumulated dispersion over D and L
D_axis = linspace(1, 30, 120);                       % ps/(nm km)
L_axis = logspace(log10(50), log10(10000), 120);     % km
[DDp, LL] = meshgrid(D_axis, L_axis);
DL_map = DDp.*LL/1e3;                                % ns/nm
nexttile;
contour_lookup(DDp, LL, DL_map, [1 2 5 10 20 50 100 200 300]);
set(gca, 'XScale', 'linear');
xlabel('Dispersion D (ps/(nm km))'); ylabel('Fiber length L (km)'); title('Accumulated dispersion D\cdot L');

% (c) S over linewidth and T_cd
nu_axis = logspace(3, 6, 120);                       % Hz
Tcd_axis = logspace(0, log10(2500), 120);     % ns
[NU, TT] = meshgrid(nu_axis, Tcd_axis);
S_map = NU.*TT*1e-9;
nexttile;
contour_lookup(NU/1e3, TT, S_map, [1e-4 3e-4 1e-3 3e-3 1e-2 3e-2 0.1 0.3 1 3]);
hold on; plot([sys_info.linewidth]/1e3, 1e9*[sys_info.N_CD]/base.symbol_rate, 'p', 'MarkerSize', 12, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'k');
text([sys_info.linewidth]/1e3*1.1, 1e9*[sys_info.N_CD]/base.symbol_rate, {sys_info.name}, 'Interpreter', 'none', 'FontWeight', 'bold');
xlabel('LO linewidth \nu (kHz)'); ylabel('CD memory T_{cd} = N_{CD}/R (ns)'); title('S = \nu\cdot T_{cd}');
title(tl, 'Lookup: parameters to (N_{CD}, S). T_{cd} = D\cdot L\cdot\lambda^2 R/c_0');

fprintf('Named systems (yellow stars in the figures): see the table printed by system_config(''list'') above.\n');

function contour_lookup(X, Y, Z, levels)
%CONTOUR_LOOKUP Labelled log-log contour chart of the actual values Z.
    [C, h] = contour(X, Y, Z, levels, 'LineWidth', 1.5);
    clabel(C, h, 'LabelSpacing', 400);
    set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
end
