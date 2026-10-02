%PLOT_MOMENTS_VS_ORDER Five plot variants of the mean and variance of the
%instantaneous EEPN distortion power versus the compensation order
%(LO-PC as reference at "order -1", CPR = order 0, polynomial order m),
%simulation versus theory.
%
%   Reads the newest Code/results/compare_moments_vs_order_*.mat written by
%   compare_moments_vs_order.m (or the file named in results_file) and
%   writes one PNG per variant (V1 additionally as vector PDF) to
%   Code/results/moments_vs_order/. No simulation is run here. Which
%   variants are drawn is set by variants_to_run (V1 was chosen; the
%   others are kept for reference, a contact sheet is written when all
%   five are drawn).
%
%   All quantities are normalized to sigma_ph^2 N' (mean) and
%   (sigma_ph^2 N')^2 (variance), N' = N_CD + 1, i.e. setup independent
%   up to O(1/N'^2). Conventions in every variant: hollow markers = exact
%   discrete theory; filled markers with bars = simulation (95 % t-interval
%   over independent replications); square markers on the gray strip =
%   LO-PC reference at order -1. The orders are discrete, so the markers
%   are not connected by lines. Label style: sentence case (first letter
%   capital), e.g. "Theory (exact)", "Compensation order m".
%     V1  stacked panels (mean above, variance below), log y, with the exact
%         fraction written above every point (large-N_CD limit values)
%     V2  ratio to LO-PC (paired per replication), mean and variance in one panel
%     V3  mean-standard-deviation plane (log-log) with iso-CV lines
%     V4  mean +/- one standard deviation band
%     V5  coefficient of variation plus relative deviation sim vs. theory

clear; close all;
addpath('..'); addpath('../configs');

% Write the figures (PNG/PDF) to disk? Default false: a plain run only draws them on screen.
% Set to true deliberately for a (re-)export.
save_results = false;

%% Input
results_file = '';                           % '' = newest compare_moments_vs_order_*.mat
script_dir = fileparts(mfilename('fullpath'));
results_dir = fullfile(script_dir, '..', 'results');
if isempty(results_file)
    files = dir(fullfile(results_dir, 'compare_moments_vs_order_*.mat'));
    assert(~isempty(files), 'No compare_moments_vs_order_*.mat in %s. Run compare_moments_vs_order.m first.', results_dir);
    [~, newest] = max([files.datenum]);
    results_file = fullfile(files(newest).folder, files(newest).name);
end
loaded = load(results_file);
r = loaded.results;
fprintf('Loaded %s\n', results_file);

out_dir = fullfile(results_dir, 'moments_vs_order');
if save_results && ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

d = prepare_data(r);

%% Figures
variants = {@plot_v1_stacked, @plot_v2_ratio, @plot_v3_plane, @plot_v4_band, @plot_v5_cv_resid};
file_tags = {'v1_stacked', 'v2_ratio_to_LOPC', 'v3_mean_std_plane', 'v4_mean_sigma_band', 'v5_cv_and_residuals'};
fig_size = {[760 700], [760 540], [760 580], [760 540], [760 700]};

variants_to_run = 1;                         % subset of 1:5

for k = variants_to_run
    fig = figure('Position', [40+30*k, 40, fig_size{k}], 'Color', 'w', 'Name', file_tags{k});
    set_font(fig, 11);
    variants{k}(fig, 1, d);
    if save_results
        exportgraphics(fig, fullfile(out_dir, [file_tags{k} '.png']), 'Resolution', 150);
        if k == 1
            exportgraphics(fig, fullfile(out_dir, [file_tags{k} '.pdf']), 'ContentType', 'vector');
        end
    end
end

if isequal(sort(variants_to_run), 1:numel(variants))
    fig = figure('Position', [20 20 1900 1050], 'Color', 'w', 'Name', 'contact sheet');
    set_font(fig, 9);
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'loose', 'Padding', 'compact');
    for k = 1:numel(variants)
        variants{k}(tl, k, d);
    end
    ax = nexttile(tl, 6); axis(ax, 'off');
    text(ax, 0, 0.95, { ...
        'Legend (all variants)', ...
        '', ...
        'Hollow markers: exact theory', ...
        'Filled markers with bars: simulation,', ...
        '    95 % t-interval over independent runs', ...
        'Gray strip, squares: LO-PC reference (order -1)', ...
        'Order 0 = CPR, m >= 1: polynomial compensation', ...
        '', ...
        strrep(d.info, '_{CD}', '_CD')}, 'VerticalAlignment', 'top', 'FontSize', 11, 'Interpreter', 'none');
    if save_results
        exportgraphics(fig, fullfile(out_dir, 'contact_sheet.png'), 'Resolution', 110);
    end
end
if save_results
    fprintf('Figures written to %s\n', out_dir);
else
    fprintf('save_results = false: no figure written to disk (set save_results = true at the top of the script to export).\n');
end

%% Data preparation
function d = prepare_data(r)
    a = r.agg;
    d.x = r.orders(:);
    d.labels = r.labels(:);
    d.mu_t = r.mu_theory/r.norm_mean;
    d.v_t = r.var_theory/r.norm_var;
    d.sd_t = sqrt(d.v_t);
    d.cv_t = d.sd_t./d.mu_t;
    d.mu_s = a.mean.est/r.norm_mean;   d.mu_ci = a.mean.ci/r.norm_mean;
    d.v_s = a.var.est/r.norm_var;      d.v_ci = a.var.ci/r.norm_var;
    d.sd_s = sqrt(d.v_s);
    d.sd_neg = d.sd_s - sqrt(max(d.v_s - d.v_ci, 0));
    d.sd_pos = sqrt(d.v_s + d.v_ci) - d.sd_s;
    d.cv_s = a.cv.est;                 d.cv_ci = a.cv.ci;

    % paired ratios to LO-PC (identical phase paths in every replication)
    M = size(r.means, 1);
    tq = tinv(0.975, M-1);
    rm = r.means./r.means(:, 1);
    rv = r.vars./r.vars(:, 1);
    d.rmu_t = d.mu_t/d.mu_t(1);        d.rv_t = d.v_t/d.v_t(1);
    d.rmu_s = mean(rm, 1).';           d.rmu_ci = tq*std(rm, 0, 1).'/sqrt(M);
    d.rv_s = mean(rv, 1).';            d.rv_ci = tq*std(rv, 0, 1).'/sqrt(M);

    % deviation sim vs. theory in percent
    d.dmu = 100*(a.mean.est./r.mu_theory - 1);   d.dmu_ci = 100*a.mean.ci./r.mu_theory;
    d.dv = 100*(a.var.est./r.var_theory - 1);    d.dv_ci = 100*a.var.ci./r.var_theory;

    % continuum guide (closed form with N', real-valued m >= 0)
    d.m_c = (0:0.05:max(d.x)).';
    mu_c = zeros(size(d.m_c)); v_c = zeros(size(d.m_c));
    for k = 1:numel(d.m_c)
        c = r.cfg; c.compensation_order = d.m_c(k);
        [mu_c(k), v_c(k)] = calculate_theoretical_moments_exact(c, 'full_compensation', 'closed_form');
    end
    d.mu_c = mu_c/r.norm_mean;  d.v_c = v_c/r.norm_var;  d.cv_c = sqrt(d.v_c)./d.mu_c;

    % Exact fractions of the large-N_CD limit (calculate_moment_fractions.m).
    % The discrete values differ by O(1/N'^2) (<~ 1e-5 here), checked below.
    [d.frac_mu, d.frac_var] = calculate_moment_fractions(d.x);
    assert(all(abs(d.frac_mu(:, 1)./d.frac_mu(:, 2)./d.mu_t - 1) < 1e-4) && ...
        all(abs(d.frac_var(:, 1)./d.frac_var(:, 2)./d.v_t - 1) < 1e-4), ...
        'Fractions do not match the exact theory.');

    d.col_mu = [0.267 0.467 0.667];     % Tol bright blue
    d.col_var = [0.933 0.400 0.467];    % Tol bright red
    d.col_ref = [0.667 0.200 0.467];    % Tol bright purple
    if isfield(r.cfg, 'system_name'), sys = r.cfg.system_name; else, sys = 'cfg'; end
    d.info = sprintf('%s: N_{CD} = %d, %s run, %d replications x %.0e symbols', ...
        sys, r.cfg.CD_memory, r.run_mode, M, r.plan.T);
    d.info_frac = 'Fractions: exact values for large N_{CD}';
    d.lab_mu = '$\mu\,/\,(\sigma_{\mathrm{ph}}^2 N^\prime)$';
    d.lab_var = '$\mathrm{Var}\,/\,(\sigma_{\mathrm{ph}}^2 N^\prime)^2$';
    d.lab_sd = '$\sqrt{\mathrm{Var}}\,/\,(\sigma_{\mathrm{ph}}^2 N^\prime)$';
    d.lab_cv = '$\mathrm{CV}=\sqrt{\mathrm{Var}}\,/\,\mu$';
end

%% Variant 1: stacked panels
function plot_v1_stacked(parent, tile, d)
    sub = new_sub(parent, tile, 2);
    title(sub, 'Mean and variance of the instantaneous EEPN power', {d.info, d.info_frac}, 'Interpreter', 'tex');
    ax1 = nexttile(sub);
    [h_th, h_sim] = overlay(ax1, d.x, d.mu_t, d.mu_s, d.mu_ci, d.col_mu, 0);
    set(ax1, 'YScale', 'log'); ylim_log(ax1, [d.mu_t; d.mu_s], 3);
    annotate_fractions(ax1, d.x, max(d.mu_t, d.mu_s + d.mu_ci), d.frac_mu, d.col_mu);
    format_order_axis(ax1, d.x, false); ylabel(ax1, d.lab_mu, 'Interpreter', 'latex');
    ref_shade(ax1);
    legend(ax1, [h_th, h_sim], {'Theory (exact)', 'Simulation, 95 % CI'}, 'Location', 'northeast');
    ax2 = nexttile(sub);
    overlay(ax2, d.x, d.v_t, d.v_s, d.v_ci, d.col_var, 0);
    set(ax2, 'YScale', 'log'); ylim_log(ax2, [d.v_t; d.v_s], 6);    % the variance axis spans more decades, so a label needs a larger factor
    annotate_fractions(ax2, d.x, max(d.v_t, d.v_s + d.v_ci), d.frac_var, d.col_var);
    format_order_axis(ax2, d.x, true); ylabel(ax2, d.lab_var, 'Interpreter', 'latex');
    ref_shade(ax2);
    linkaxes([ax1, ax2], 'x');
end

%% Variant 2: ratio to the LO-PC reference
function plot_v2_ratio(parent, tile, d)
    sub = new_sub(parent, tile, 1);
    title(sub, 'Gain over LO-PC (ratio to the reference, paired runs)', d.info, 'Interpreter', 'tex');
    ax = nexttile(sub);
    [h_th1, h_sim1] = overlay(ax, d.x, d.rmu_t, d.rmu_s, d.rmu_ci, d.col_mu, -0.07);
    [h_th2, h_sim2] = overlay(ax, d.x, d.rv_t, d.rv_s, d.rv_ci, d.col_var, 0.07);
    yline(ax, 1, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 1, 'HandleVisibility', 'off');
    set(ax, 'YScale', 'log'); ylim_log(ax, [d.rmu_t; d.rv_t; d.rv_s]);
    format_order_axis(ax, d.x, true);
    ylabel(ax, 'Ratio to LO-PC (LO-PC = 1)');
    ref_shade(ax);
    legend(ax, [h_th1, h_sim1, h_th2, h_sim2], {'Mean, theory', 'Mean, simulation', ...
        'Variance, theory', 'Variance, simulation'}, 'Location', 'southwest');
end

%% Variant 3: mean-standard-deviation plane
function plot_v3_plane(parent, tile, d)
    sub = new_sub(parent, tile, 1);
    title(sub, 'Mean-std plane (level and shape)', d.info, 'Interpreter', 'tex');
    ax = nexttile(sub); hold(ax, 'on');
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xl = [min([d.mu_t; d.mu_s])/1.6, max([d.mu_t; d.mu_s])*1.6];
    yl = [min([d.sd_t; d.sd_s])/1.6, max([d.sd_t; d.sd_s])*1.6];
    xlim(ax, xl); ylim(ax, yl);
    for cv = [1 0.5 0.25 0.1]                % iso-CV lines
        plot(ax, xl, cv*xl, '-', 'Color', [0.82 0.82 0.82], 'LineWidth', 0.8, 'HandleVisibility', 'off');
        if cv*xl(2) <= yl(2)
            text(ax, xl(2)/1.04, cv*xl(2)/1.04, sprintf('CV = %g', cv), 'Color', [0.5 0.5 0.5], ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 9);
        else
            text(ax, yl(2)/cv/1.04, yl(2)/1.04, sprintf('CV = %g', cv), 'Color', [0.5 0.5 0.5], ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 9);
        end
    end
    ref = d.x < 0;
    h_th = plot(ax, d.mu_t(~ref), d.sd_t(~ref), 'o', 'Color', [0.2 0.2 0.2], 'MarkerFaceColor', 'w', ...
        'MarkerSize', 9, 'LineWidth', 1.2);
    plot(ax, d.mu_t(ref), d.sd_t(ref), 's', 'Color', d.col_ref, 'MarkerFaceColor', 'w', 'MarkerSize', 10, ...
        'LineWidth', 1.4, 'HandleVisibility', 'off');
    cols = repmat([0.2 0.2 0.2], numel(d.x), 1); cols(ref, :) = d.col_ref;
    h_sim = [];
    for k = 1:numel(d.x)
        mk = 'o'; if ref(k), mk = 's'; end
        h = errorbar(ax, d.mu_s(k), d.sd_s(k), d.sd_neg(k), d.sd_pos(k), d.mu_ci(k), d.mu_ci(k), mk, ...
            'Color', cols(k, :), 'MarkerFaceColor', cols(k, :), 'MarkerSize', 4.5, 'LineWidth', 1, 'CapSize', 4);
        if k == 2, h_sim = h; end            % legend handle (any non-ref point)
        if ref(k), tag = 'LO-PC'; elseif d.x(k) == 0, tag = '0 (CPR)'; else, tag = sprintf('%d', d.x(k)); end
        text(ax, d.mu_t(k)/1.08, d.sd_t(k)*1.1, tag, 'FontSize', 9, 'Color', cols(k, :), ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');   % upper left: the curve runs up-right
    end
    grid(ax, 'on'); box(ax, 'on');
    xlabel(ax, d.lab_mu, 'Interpreter', 'latex'); ylabel(ax, d.lab_sd, 'Interpreter', 'latex');
    legend(ax, [h_th, h_sim], {'Theory (exact)', 'Simulation, 95 % CI'}, 'Location', 'southeast');
end

%% Variant 4: mean +/- sigma band
function plot_v4_band(parent, tile, d)
    sub = new_sub(parent, tile, 1);
    title(sub, 'Mean \pm 1 standard deviation (spread of the instantaneous power)', d.info, 'Interpreter', 'tex');
    ax = nexttile(sub); hold(ax, 'on');
    ref = d.x < 0; xp = d.x(~ref);
    lo = max(d.mu_t - d.sd_t, d.mu_t*1e-3); hi = d.mu_t + d.sd_t;
    p = patch(ax, [xp; flipud(xp)], [lo(~ref); flipud(hi(~ref))], d.col_mu, 'FaceAlpha', 0.22, 'EdgeColor', 'none');
    patch(ax, [-1.12 -0.88 -0.88 -1.12], [lo(ref) lo(ref) hi(ref) hi(ref)], d.col_ref, ...
        'FaceAlpha', 0.30, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    h_mu = plot(ax, xp, d.mu_t(~ref), 'o', 'Color', d.col_mu, 'MarkerFaceColor', 'w', 'MarkerSize', 8, 'LineWidth', 1.2);
    plot(ax, d.x(ref), d.mu_t(ref), 's', 'Color', d.col_ref, 'MarkerFaceColor', 'w', 'MarkerSize', 9, ...
        'LineWidth', 1.2, 'HandleVisibility', 'off');
    dx = 0.2;
    neg = min(d.sd_s, 0.98*d.mu_s);          % keep the lower whisker positive on the log axis
    h_sim = [];
    for k = 1:numel(d.x)
        if ref(k), c = d.col_ref; mk = 's'; else, c = d.col_mu; mk = 'o'; end
        h = errorbar(ax, d.x(k) + dx, d.mu_s(k), neg(k), d.sd_s(k), mk, 'Color', c, 'MarkerFaceColor', c, ...
            'MarkerSize', 4.5, 'LineWidth', 1.1, 'CapSize', 5);
        if k == 2, h_sim = h; end
    end
    set(ax, 'YScale', 'log'); ylim_log(ax, [lo; hi]);
    format_order_axis(ax, d.x, true);
    ylabel(ax, '$\mu\pm\sqrt{\mathrm{Var}}\,$ in units of $\sigma_{\mathrm{ph}}^2 N^\prime$', 'Interpreter', 'latex');
    ref_shade(ax);
    legend(ax, [p, h_mu, h_sim], {'Theory: \mu \pm \sigma', 'Theory: \mu', 'Simulation: mean \pm \sigma  (offset +0.2)'}, ...
        'Location', 'northeast', 'Interpreter', 'tex');
end

%% Variant 5: coefficient of variation and residuals
function plot_v5_cv_resid(parent, tile, d)
    sub = new_sub(parent, tile, 2);
    title(sub, 'Shape (CV) and agreement of simulation with theory', d.info, 'Interpreter', 'tex');
    ax1 = nexttile(sub);
    [h_th, h_sim] = overlay(ax1, d.x, d.cv_t, d.cv_s, d.cv_ci, [0.2 0.2 0.2], 0);
    h_c = plot(ax1, d.m_c, d.cv_c, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.8);
    ylim(ax1, [0 1.05]);
    format_order_axis(ax1, d.x, false); ylabel(ax1, d.lab_cv, 'Interpreter', 'latex');
    ref_shade(ax1);
    legend(ax1, [h_th, h_sim, h_c], {'Theory (exact)', 'Simulation, 95 % CI', 'Continuum guide (real m)'}, ...
        'Location', 'northeast');
    ax2 = nexttile(sub); hold(ax2, 'on');
    yline(ax2, 0, '-', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off');
    ref = d.x < 0;
    h1 = errorbar(ax2, d.x - 0.08, d.dmu, d.dmu_ci, 'o', 'Color', d.col_mu, 'MarkerFaceColor', d.col_mu, ...
        'MarkerSize', 4.5, 'LineWidth', 1, 'CapSize', 5);
    h2 = errorbar(ax2, d.x + 0.08, d.dv, d.dv_ci, 'o', 'Color', d.col_var, 'MarkerFaceColor', d.col_var, ...
        'MarkerSize', 4.5, 'LineWidth', 1, 'CapSize', 5);
    lim = 1.15*max(abs([d.dmu + sign(d.dmu).*d.dmu_ci; d.dv + sign(d.dv).*d.dv_ci]));
    ylim(ax2, [-lim lim]);
    format_order_axis(ax2, d.x, true);
    ylabel(ax2, 'Simulation vs. theory (%)');
    ref_shade(ax2, ref);
    legend(ax2, [h1, h2], {'Mean', 'Variance'}, 'Location', 'northeast');
    linkaxes([ax1, ax2], 'x');
end

%% Helpers
function sub = new_sub(parent, tile, rows)
%NEW_SUB tiledlayout with the given number of rows, either as a figure's
%   layout or nested into the given tile of a parent layout.
    sub = tiledlayout(parent, rows, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    if ~isa(parent, 'matlab.ui.Figure')
        sub.Layout.Tile = tile;
    end
end

function [h_th, h_sim] = overlay(ax, x, y_th, y_sim, y_ci, col, dx)
%OVERLAY Theory (hollow markers) and simulation (filled markers, CI bars)
%   on the order axis; the LO-PC point (x < 0) gets square markers. The
%   orders are discrete, so nothing is connected.
    hold(ax, 'on');
    ref = x < 0;
    h_th = plot(ax, x(~ref), y_th(~ref), 'o', 'Color', col, 'MarkerFaceColor', 'w', ...
        'MarkerSize', 8, 'LineWidth', 1.2);
    plot(ax, x(ref), y_th(ref), 's', 'Color', col, 'MarkerFaceColor', 'w', 'MarkerSize', 9, ...
        'LineWidth', 1.2, 'HandleVisibility', 'off');
    h_sim = errorbar(ax, x(~ref) + dx, y_sim(~ref), y_ci(~ref), 'o', 'Color', col, 'MarkerFaceColor', col, ...
        'MarkerSize', 4.5, 'LineWidth', 1, 'CapSize', 5);
    errorbar(ax, x(ref) + dx, y_sim(ref), y_ci(ref), 's', 'Color', col, 'MarkerFaceColor', col, ...
        'MarkerSize', 4.5, 'LineWidth', 1, 'CapSize', 5, 'HandleVisibility', 'off');
end

function format_order_axis(ax, x, show_labels)
%FORMAT_ORDER_AXIS Tick labels LO-PC | 0 (CPR) | 1 | 2 | ... on the order axis.
    lab = arrayfun(@(v) sprintf('%d', v), x, 'UniformOutput', false);
    lab(x == -1) = {'LO-PC'};
    lab(x == 0) = {'0 (CPR)'};
    ax.XTick = x;
    ax.XTickLabel = lab;
    xlim(ax, [min(x) - 0.7, max(x) + 0.7]);
    grid(ax, 'on'); box(ax, 'on');
    if show_labels
        xlabel(ax, 'Compensation order {\it m}');
    else
        ax.XTickLabel = [];
    end
end

function ref_shade(ax, ~)
%REF_SHADE Gray strip behind the LO-PC reference (x < -0.5) and a "ref."
%   tag; freezes the current axis limits first.
    xl = xlim(ax); yl = ylim(ax);
    xlim(ax, xl); ylim(ax, yl);
    p = patch(ax, [xl(1) -0.5 -0.5 xl(1)], [yl(1) yl(1) yl(2) yl(2)], [0.93 0.93 0.93], ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    uistack(p, 'bottom');
    if strcmp(ax.YScale, 'log')
        ytxt = yl(1)*1.15;
    else
        ytxt = yl(1) + 0.04*(yl(2) - yl(1));
    end
    text(ax, mean([xl(1), -0.5]), ytxt, 'Ref.', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'Color', [0.45 0.45 0.45], 'FontSize', 9);
end

function ylim_log(ax, vals, top_factor)
%YLIM_LOG y limits with a small margin around the given positive values;
%   top_factor (default 1.8) leaves room above the data, e.g. for labels.
    if nargin < 3
        top_factor = 1.8;
    end
    vals = vals(isfinite(vals) & vals > 0);
    ylim(ax, [min(vals)/1.8, max(vals)*top_factor]);
end

function annotate_fractions(ax, x, y_top, frac, col)
%ANNOTATE_FRACTIONS Write the exact fraction n/d (stacked, LaTeX) above
%   every point, above the upper end of the confidence bar y_top.
    for k = 1:numel(x)
        text(ax, x(k), y_top(k)*1.22, sprintf('$\\frac{%d}{%d}$', frac(k, 1), frac(k, 2)), ...
            'Interpreter', 'latex', 'FontSize', 8, 'Color', col, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end

function set_font(fig, sz)
    if exist('fontsize', 'file') || exist('fontsize', 'builtin')
        fontsize(fig, sz, 'points');
    end
end
