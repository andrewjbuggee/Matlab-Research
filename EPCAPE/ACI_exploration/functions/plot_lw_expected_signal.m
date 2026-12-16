%% Figure: the longwave signal of droplet number to expect, and how well the model matches the pyrgeometer
%
% DESCRIPTION:
%   (a) The change of LW down at the surface per unit ln N_d at a fixed
%       liquid water path, from libRadtran, for three ranges of droplet
%       number. The grey bars at the bottom are a histogram of the observed
%       scenes, scaled to a height of 1; they only show where the scenes are.
%   (b) The same for the 24-h mean of the shortwave (negative: more droplets
%       dim the sun) and for the longwave (positive), in the same units and
%       on one axis.
%   (c) libRadtran minus pyrgeometer at the radiosonde launches, with the
%       measured sounding in the model, under black cloud and under clear
%       sky.
%
% INPUTS:
%   signal   - struct with
%                lwp_gm2 (n x 1), slope_Wm2 (n x 3), nd_labels (cell, 3)   panel (a)
%                scene_lwp_gm2                                             scenes, for the bars
%                sw_lwp_gm2, sw_slope_Wm2, lw_slope_Wm2                    panel (b)
%   closure  - table with pyrgeometer_Wm2, model_Wm2, is_cloud (logical)
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: apply_nice_log_ticks.m, EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_lw_expected_signal(signal, closure, style, png_path)

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 13.2 4.4]);
layout = tiledlayout(fig, 1, 3, 'TileSpacing', 'loose', 'Padding', 'compact');


% ---------------------------------------------------------------------
% ------------- (a) longwave change per unit ln N_d -------------------
% ---------------------------------------------------------------------

ax = nexttile(layout);
hold(ax, 'on');

% where the scenes are: bars scaled so that the tallest one is 1 W m-2 high
edges_gm2 = logspace(log10(5), log10(300), 19);
share = histcounts(signal.scene_lwp_gm2, edges_gm2) / nnz(isfinite(signal.scene_lwp_gm2));
for bb = 1:numel(share)
    patch(ax, edges_gm2([bb bb+1 bb+1 bb]), [0 0 1 1] * share(bb) / max(share), style.color.band, 'EdgeColor', 'w');
end
text(ax, 285, 1.06, 'where the scenes are', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
    'FontSize', style.font.note, 'Color', style.color.inkSoft);

lines = gobjects(3, 1);
for nn = 1:3
    lines(nn) = plot(ax, signal.lwp_gm2, signal.slope_Wm2(:, nn), '-', 'Color', style.color.ordinal3(nn, :), 'LineWidth', 2);
end
set(ax, 'XScale', 'log');
xlim(ax, [5 300]);  ylim(ax, [0 5.5]);
apply_nice_log_ticks(ax, 'x');
furnish(ax, style, 'Liquid water path (g m^{-2})', 'Change of LW down per unit ln N_d (W m^{-2})', '(a) Longwave response to droplet number');
legend(ax, lines, signal.nd_labels, 'Location', 'northeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% ---------------------------------------------------------------------
% --------------- (b) shortwave and longwave together -----------------
% ---------------------------------------------------------------------

ax = nexttile(layout);
hold(ax, 'on');
plot(ax, [5 300], [0 0], '-', 'Color', style.color.reference, 'LineWidth', style.line.reference, 'HandleVisibility', 'off');
sw = plot(ax, signal.sw_lwp_gm2, signal.sw_slope_Wm2, '-', 'Color', style.color.orange, 'LineWidth', 2);
lw = plot(ax, signal.sw_lwp_gm2, signal.lw_slope_Wm2, '-', 'Color', style.color.blue, 'LineWidth', 2);
set(ax, 'XScale', 'log');
xlim(ax, [5 300]);  ylim(ax, [-35 10]);
apply_nice_log_ticks(ax, 'x');
furnish(ax, style, 'Liquid water path (g m^{-2})', 'Change per unit ln N_d, 24-h mean (W m^{-2})', '(b) The shortwave response is far larger');
legend(ax, [lw sw], {'longwave down', 'shortwave down'}, 'Location', 'southwest', 'Box', 'off', ...
    'FontSize', style.font.note, 'TextColor', style.color.ink);


% ---------------------------------------------------------------------
% ------------------- (c) model against pyrgeometer -------------------
% ---------------------------------------------------------------------

ax = nexttile(layout);
hold(ax, 'on');
plot(ax, [260 430], [0 0], '-', 'Color', style.color.reference, 'LineWidth', style.line.reference, 'HandleVisibility', 'off');
difference = closure.model_Wm2 - closure.pyrgeometer_Wm2;

clear_sky = scatter(ax, closure.pyrgeometer_Wm2(~closure.is_cloud), difference(~closure.is_cloud), 16, style.color.orange, ...
    'o', 'LineWidth', 1);
cloudy = scatter(ax, closure.pyrgeometer_Wm2(closure.is_cloud), difference(closure.is_cloud), 16, style.color.blue, ...
    'o', 'filled', 'MarkerFaceAlpha', 0.7);
xlim(ax, [260 430]);  ylim(ax, [-30 12]);
furnish(ax, style, 'Measured LW down (W m^{-2})', 'libRadtran - pyrgeometer (W m^{-2})', '(c) Model and pyrgeometer at the launches');
legend(ax, [cloudy clear_sky], ...
    {sprintf('black cloud: %.1f \\pm %.1f W m^{-2} (n = %d)', mean(difference(closure.is_cloud)), std(difference(closure.is_cloud)), nnz(closure.is_cloud)), ...
     sprintf('clear sky: %.1f \\pm %.1f W m^{-2} (n = %d)', mean(difference(~closure.is_cloud)), std(difference(~closure.is_cloud)), nnz(~closure.is_cloud))}, ...
    'Location', 'southeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


%% ----- axis labels, title and styling shared by the panels -----
function furnish(ax, style, x_label, y_label, panel_title)

set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', 'Layer', 'bottom', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1);
xlabel(ax, x_label, 'FontSize', style.font.label);
ylabel(ax, y_label, 'FontSize', style.font.label);
title(ax, panel_title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

end
