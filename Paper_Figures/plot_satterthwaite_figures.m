%PLOT_SATTERTHWAITE_FIGURES Paper figures fig:block:satt and fig:block:satt_awgn as PNG, from the CSVs of
%export_satterthwaite_awgn_for_paper.m (CCDFs) and experiments/export_satterthwaite_for_paper.m (B_eff).
%
%   CCDF_Satterthwaite.png       EEPN only: generalized chi-square vs. Satterthwaite (scaled
%                                chi-square) of the block-averaged EEPN distortion power for LO-PC,
%                                CPR and TR, with B_eff(B) of each block length
%   CCDF_Satterthwaite_AWGN.png  CPR with AWGN of s times the mean EEPN distortion power: exact,
%                                Satterthwaite of the sum, Satterthwaite of EEPN convolved with AWGN
%
%   Export: both PNGs and run_info_<script>.json.

clear; close all;
addpath('..');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
data_dir = eepn.io.export_folder('blocklength');
out_dir = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'eepn_jlt_shared', 'figures');

schemes = {'LOPC', 'CPR', 'TR'};
scheme_titles = {'LO-PC', 'CPR ($P=0$)', 'TR ($P=1$)'};
multipliers_eepn_only = [0.25 1 4 16];      % B/N_CD of the first figure
multipliers_awgn = [1 8 64];                % B/N_CD of the second figure
awgn_ratio = 10;                            % s of the second figure

% Columns: PowerNorm,PDF_exact,CCDF_exact,PDF_satt_sum,CCDF_satt_sum,PDF_satt_conv,CCDF_satt_conv,PDF_awgn,CCDF_awgn
read_curves = @(scheme, multiplier, s) readmatrix(fullfile(data_dir, ...
    sprintf('satt_awgn_%s_B%g_s%g.csv', scheme, multiplier, s)), 'NumHeaderLines', 1);

%% Figure 1: EEPN only, generalized chi-square vs. Satterthwaite
colors = [0.49 0.18 0.56; 0 0.45 0.74; 0.47 0.67 0.19; 0.85 0.33 0.1];
figure_eepn = figure('Units', 'inches', 'Position', [1 1 3.5 2.6], 'Color', 'w');
layout = tiledlayout(figure_eepn, 1, numel(schemes), 'TileSpacing', 'tight', 'Padding', 'compact');
legend_lines = gobjects(1, numel(multipliers_eepn_only) + 2);
label_heights = 10.^(-3.1 - 0.55*(0:numel(multipliers_eepn_only)));
for c = 1:numel(schemes)
    ax = nexttile(layout); hold(ax, 'on'); set(ax, 'FontSize', 7, 'YScale', 'log');
    for j = 1:numel(multipliers_eepn_only)
        curves = read_curves(schemes{c}, multipliers_eepn_only(j), 0);
        legend_lines(j) = plot(ax, curves(:, 1), curves(:, 3), '-', 'Color', colors(j, :), 'LineWidth', 1.2);
        plot(ax, curves(:, 1), curves(:, 5), '--', 'Color', colors(j, :), 'LineWidth', 1.0);
    end
    ylim(ax, [1e-6 1]); xlim(ax, [0 4.6]); set(ax, 'XTick', [0 2 4]); grid(ax, 'on');
    % B_eff(B) of each block length (exact theory), lower left
    effective = readtable(fullfile(data_dir, [schemes{c} '_effective_blocklength.csv']));
    beff = interp1(effective.L_over_NCD, effective.Beff, multipliers_eepn_only);
    text(ax, 0.15, label_heights(1), '$B_{\mathrm{eff}}(B)$', 'Interpreter', 'latex', 'FontSize', 6.5, ...
        'HorizontalAlignment', 'left', 'BackgroundColor', 'w', 'Margin', 0.5);
    for j = 1:numel(multipliers_eepn_only)
        text(ax, 0.15, label_heights(j + 1), sprintf('%.1f', beff(j)), 'Color', colors(j, :), 'FontSize', 6.5, ...
            'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'BackgroundColor', 'w', 'Margin', 0.5);
    end
    title(ax, scheme_titles{c}, 'Interpreter', 'latex', 'FontSize', 8);
    if c > 1, set(ax, 'YTickLabel', []); else, ylabel(ax, 'CCDF'); end
end
legend_lines(end-1) = plot(ax, nan, nan, 'k-', 'LineWidth', 1.2);
legend_lines(end) = plot(ax, nan, nan, 'k--');
xlabel(layout, 'Block-averaged EEPN distortion power / mean', 'FontSize', 8);
lg = legend(legend_lines, [arrayfun(@(m) sprintf('$B=%g\\,N_{\\mathrm{CD}}$', m), multipliers_eepn_only, 'UniformOutput', false), ...
    {'Gen. chi-square', 'Satterthwaite'}], 'Interpreter', 'latex', 'FontSize', 6.5, 'NumColumns', 3);
lg.Layout.Tile = 'north';

%% Figure 2: CPR with AWGN
figure_awgn = figure('Units', 'inches', 'Position', [1 1 3.5 2.6], 'Color', 'w');
layout = tiledlayout(figure_awgn, 1, numel(multipliers_awgn), 'TileSpacing', 'tight', 'Padding', 'compact');
for j = 1:numel(multipliers_awgn)
    curves = read_curves('CPR', multipliers_awgn(j), awgn_ratio);
    ax = nexttile(layout); hold(ax, 'on'); set(ax, 'FontSize', 7, 'YScale', 'log');
    exact_line = plot(ax, curves(:, 1), curves(:, 3), 'k-', 'LineWidth', 1.3);
    sum_line = plot(ax, curves(:, 1), curves(:, 5), '--', 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);
    convolution_line = plot(ax, curves(:, 1), curves(:, 7), ':', 'Color', [0 0.45 0.74], 'LineWidth', 1.6);
    ylim(ax, [1e-6 1]); grid(ax, 'on');
    xlim(ax, [1 curves(find(curves(:, 3) < 1e-6, 1), 1)]);
    title(ax, sprintf('$B=%d\\,N_{\\mathrm{CD}}$', multipliers_awgn(j)), 'Interpreter', 'latex', 'FontSize', 8);
    if j > 1, set(ax, 'YTickLabel', []); else, ylabel(ax, 'CCDF'); end
end
xlabel(layout, 'Block-averaged power / mean', 'FontSize', 8);
lg = legend([exact_line sum_line convolution_line], {'Exact', 'Satterthwaite of the sum', 'Satterthwaite of EEPN $\ast$ AWGN'}, ...
    'Interpreter', 'latex', 'Orientation', 'horizontal', 'FontSize', 6.5, 'NumColumns', 2);
lg.Layout.Tile = 'north';

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    exportgraphics(figure_eepn, fullfile(out_dir, 'CCDF_Satterthwaite.png'), 'Resolution', 300);
    exportgraphics(figure_awgn, fullfile(out_dir, 'CCDF_Satterthwaite_AWGN.png'), 'Resolution', 300);
    parameters = struct('data_dir', data_dir, 'schemes', {schemes}, 'multipliers_eepn_only', multipliers_eepn_only, ...
        'multipliers_awgn', multipliers_awgn, 'awgn_ratio', awgn_ratio);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, struct(), ...
        {'CCDF_Satterthwaite.png', 'CCDF_Satterthwaite_AWGN.png'});
end
