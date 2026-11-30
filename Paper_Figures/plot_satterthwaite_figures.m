%PLOT_SATTERTHWAITE_FIGURES Paper figures of Sec. sec:statistics:satterthwaite (eepn_jlt_shared):
%   fig:block:satt       figures/CCDF_Satterthwaite.png       EEPN only: generalized chi-square vs.
%                                                             scaled chi-square (Satterthwaite),
%                                                             LO-PC, CPR, TR, B = 0.25, 1, 4, 16 N_CD,
%                                                             with B_eff(B) of each curve (lower left)
%   fig:block:satt_awgn  figures/CCDF_Satterthwaite_AWGN.png  CPR with AWGN power 10 x mean EEPN
%                                                             distortion power, B = 1, 8, 64 N_CD:
%                                                             exact, Satterthwaite of the sum,
%                                                             Satterthwaite of EEPN convolved with AWGN
%
%   Reads the CSVs written by export_satterthwaite_awgn_for_paper.m (Tex_Code/data/blocklength/).
%   Writes the PNGs only if save_figures (default false; or set EEPN_SATT_FIG_SAVE=1),
%   to out_dir (default: eepn_jlt_shared/figures/). Without saving, the figures are shown.

clear; close all;

save_figures = false;
if strcmp(getenv('EEPN_SATT_FIG_SAVE'), '1')
    save_figures = true;
end
root = fullfile(fileparts(mfilename('fullpath')), '..', '..');
data_dir = fullfile(root, 'Tex_Code', 'data', 'blocklength');
out_dir = fullfile(root, 'eepn_jlt_shared', 'figures');
if ~isempty(getenv('EEPN_SATT_FIG_DIR'))
    out_dir = getenv('EEPN_SATT_FIG_DIR');
end
vis = 'on'; if save_figures, vis = 'off'; end

%% Figure 1: EEPN only, generalized chi-square vs. Satterthwaite
cs = {'LO', 'CPR', 'TR'};
tt = {'LO-PC', 'CPR ($P=0$)', 'TR ($P=1$)'};
mults = [0.25 1 4 16];
cols = [0.49 0.18 0.56; 0 0.45 0.74; 0.47 0.67 0.19; 0.85 0.33 0.1];
f1 = figure('Visible', vis, 'Units', 'inches', 'Position', [1 1 3.5 2.6], 'Color', 'w');
tl = tiledlayout(f1, 1, 3, 'TileSpacing', 'tight', 'Padding', 'compact');
h = gobjects(1, numel(mults) + 2);
cs_beff = {'LOPC', 'CPR', 'TR'};
ytxt = 10.^(-3.1 - 0.55*(0:numel(mults)));
for c = 1:numel(cs)
    ax = nexttile(tl); hold(ax, 'on'); set(ax, 'FontSize', 7, 'YScale', 'log');
    for j = 1:numel(mults)
        T = read_case(data_dir, cs{c}, mults(j), 0);
        h(j) = plot(ax, T(:, 1), T(:, 3), '-', 'Color', cols(j, :), 'LineWidth', 1.2);   % CCDF_exact
        plot(ax, T(:, 1), T(:, 5), '--', 'Color', cols(j, :), 'LineWidth', 1.0);          % CCDF_satt_sum
    end
    ylim(ax, [1e-6 1]); xlim(ax, [0 4.6]); set(ax, 'XTick', [0 2 4]); grid(ax, 'on');
    % B_eff(B) of each Satterthwaite curve (exact, from <case>_effective_blocklength.csv), lower left
    E = readtable(fullfile(data_dir, [cs_beff{c} '_effective_blocklength.csv']));
    beff = interp1(E.L_over_NCD, E.Beff, mults);
    text(ax, 0.15, ytxt(1), '$B_{\mathrm{eff}}(B)$', 'Interpreter', 'latex', 'FontSize', 6.5, ...
        'HorizontalAlignment', 'left', 'BackgroundColor', 'w', 'Margin', 0.5);
    for j = 1:numel(mults)
        text(ax, 0.15, ytxt(j + 1), sprintf('%.1f', beff(j)), 'Color', cols(j, :), 'FontSize', 6.5, ...
            'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'BackgroundColor', 'w', 'Margin', 0.5);
    end
    title(ax, tt{c}, 'Interpreter', 'latex', 'FontSize', 8);
    if c > 1, set(ax, 'YTickLabel', []); else, ylabel(ax, 'CCDF'); end
end
h(end-1) = plot(ax, nan, nan, 'k-', 'LineWidth', 1.2);
h(end) = plot(ax, nan, nan, 'k--');
xlabel(tl, 'Block-averaged EEPN distortion power / mean', 'FontSize', 8);
lg = legend(h, [arrayfun(@(m) sprintf('$B=%g\\,N_{\\mathrm{CD}}$', m), mults, 'UniformOutput', false), ...
    {'Gen. chi-square', 'Satterthwaite'}], 'Interpreter', 'latex', 'FontSize', 6.5, 'NumColumns', 3);
lg.Layout.Tile = 'north';

%% Figure 2: CPR with AWGN (s = 10)
mults2 = [1 8 64];
s = 10;
f2 = figure('Visible', vis, 'Units', 'inches', 'Position', [1 1 3.5 2.6], 'Color', 'w');
tl = tiledlayout(f2, 1, 3, 'TileSpacing', 'tight', 'Padding', 'compact');
for j = 1:numel(mults2)
    T = read_case(data_dir, 'CPR', mults2(j), s);
    ax = nexttile(tl); hold(ax, 'on'); set(ax, 'FontSize', 7, 'YScale', 'log');
    h1 = plot(ax, T(:, 1), T(:, 3), 'k-', 'LineWidth', 1.3);                             % exact
    h2 = plot(ax, T(:, 1), T(:, 5), '--', 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);  % Satterthwaite of the sum
    h3 = plot(ax, T(:, 1), T(:, 7), ':', 'Color', [0 0.45 0.74], 'LineWidth', 1.6);     % Satterthwaite of EEPN * AWGN
    ylim(ax, [1e-6 1]); grid(ax, 'on');
    xl = T(find(T(:, 3) < 1e-6, 1), 1);
    xlim(ax, [1 xl]);
    title(ax, sprintf('$B=%d\\,N_{\\mathrm{CD}}$', mults2(j)), 'Interpreter', 'latex', 'FontSize', 8);
    if j > 1, set(ax, 'YTickLabel', []); else, ylabel(ax, 'CCDF'); end
end
xlabel(tl, 'Block-averaged power / mean', 'FontSize', 8);
lg = legend([h1 h2 h3], {'Exact', 'Satterthwaite of the sum', 'Satterthwaite of EEPN $\ast$ AWGN'}, ...
    'Interpreter', 'latex', 'Orientation', 'horizontal', 'FontSize', 6.5, 'NumColumns', 2);
lg.Layout.Tile = 'north';

%% Export
if save_figures
    exportgraphics(f1, fullfile(out_dir, 'CCDF_Satterthwaite.png'), 'Resolution', 300);
    exportgraphics(f2, fullfile(out_dir, 'CCDF_Satterthwaite_AWGN.png'), 'Resolution', 300);
    fprintf('Figures written to %s\n', out_dir);
else
    fprintf('save_figures = false: nothing written (set EEPN_SATT_FIG_SAVE=1 to export).\n');
end

function T = read_case(data_dir, name, mult, s)
%READ_CASE Columns: PowerNorm,PDF_exact,CCDF_exact,PDF_satt_sum,CCDF_satt_sum,PDF_satt_conv,CCDF_satt_conv,PDF_awgn,CCDF_awgn
    T = readmatrix(fullfile(data_dir, sprintf('satt_awgn_%s_B%g_s%g.csv', name, mult, s)), 'NumHeaderLines', 1);
end
