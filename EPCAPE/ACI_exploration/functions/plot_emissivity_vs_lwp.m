%% Figure: the longwave of a black cloud, and how far each scene is from it
%
% DESCRIPTION:
%   (a) Measured LW down against the LW down that a black cloud with the same
%       surface air and cloud base would give (the fit to the thick scenes).
%       Scenes on the 1:1 line are black; scenes below it are not.
%   (b) The effective emissivity of every scene against its liquid water
%       path: the share of the black-cloud effect that the scene reaches. The
%       black line is the median in equal-count bins, with the middle half
%       of the scenes as bars. The blue curves are libRadtran calculations
%       for three droplet numbers; the distance between them is the whole
%       signal that droplet number can have in the longwave.
%
% INPUTS:
%   W        - scene table with lw_Wm2, lw_black_Wm2, emissivity, lwp_gm2
%   rt       - struct: lwp_gm2 (n x 1), nd_cm3 (1 x 3), emissivity (n x 3)
%   class_edges_gm2 - edges of the liquid water path classes (g m-2)
%   class_names     - string array, one name per class (three classes)
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: binned_statistics.m, apply_nice_log_ticks.m, EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_emissivity_vs_lwp(W, rt, class_edges_gm2, class_names, style, png_path)

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 12 5]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');


% ---------------------------------------------------------------------
% ----------------- (a) measured against black cloud ------------------
% ---------------------------------------------------------------------

ax = nexttile(layout);
hold(ax, 'on');
axis_limits = [325 425];                                          % W m-2

plot(ax, axis_limits, axis_limits, '-', 'Color', style.color.reference, 'LineWidth', style.line.reference, 'HandleVisibility', 'off');
text(ax, axis_limits(1) + 4, axis_limits(1) + 8, 'black cloud (1:1)', 'Rotation', 45, 'FontSize', style.font.note, ...
    'Color', style.color.inkSoft, 'VerticalAlignment', 'bottom');

n_classes = numel(class_names);
handles = gobjects(n_classes, 1);
class_colors = [style.color.orange; style.color.ordinal3(1, :); style.color.ordinal3(3, :)];     % thin stands out
for cc = n_classes:-1:1                                           % the thin scenes are drawn last, on top
    in_class = W.lwp_gm2 > class_edges_gm2(cc) & W.lwp_gm2 <= class_edges_gm2(cc + 1);
    scatter(ax, W.lw_black_Wm2(in_class), W.lw_Wm2(in_class), style.marker.point, class_colors(cc, :), 'filled', ...
        'MarkerFaceAlpha', 0.55, 'HandleVisibility', 'off');
    % an empty point with a larger marker for the legend
    handles(cc) = plot(ax, NaN, NaN, 'o', 'MarkerSize', style.marker.bin, 'MarkerFaceColor', class_colors(cc, :), 'MarkerEdgeColor', 'none', ...
        'DisplayName', sprintf('%s, %g-%g g m^{-2}', class_names(cc), class_edges_gm2(cc), class_edges_gm2(cc + 1)));
end
axis(ax, 'square');
xlim(ax, axis_limits);  ylim(ax, axis_limits);
furnish(ax, style, 'LW down of a black cloud at the same temperatures (W m^{-2})', 'Measured LW down (W m^{-2})', ...
    '(a) Thick clouds are black, thin clouds fall short');
legend(ax, handles, 'Location', 'southeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% ---------------------------------------------------------------------
% ------------ (b) effective emissivity against the LWP ---------------
% ---------------------------------------------------------------------

ax = nexttile(layout);
hold(ax, 'on');
scatter(ax, W.lwp_gm2, W.emissivity, style.marker.point, [0.72 0.72 0.71], 'filled', 'MarkerFaceAlpha', 0.45);

rt_lines = gobjects(numel(rt.nd_cm3), 1);
for nn = 1:numel(rt.nd_cm3)
    rt_lines(nn) = plot(ax, rt.lwp_gm2, rt.emissivity(:, nn), '-', 'Color', style.color.ordinal3(nn, :), 'LineWidth', 1.8);
end

edges_gm2 = [5 10 15 20 25 30 40 50 75 100 150 300];
T = binned_statistics(W.lwp_gm2, W.emissivity, edges_gm2, 20);
median_line = errorbar(ax, T.x_median, T.y_median, T.y_median - T.y_p25, T.y_p75 - T.y_median, 'o-', ...
    'Color', style.color.ink, 'MarkerFaceColor', style.color.ink, 'MarkerSize', 4.5, 'LineWidth', 1.2, 'CapSize', 0);

set(ax, 'XScale', 'log');
xlim(ax, [5 300]);  ylim(ax, [0.3 1.1]);
apply_nice_log_ticks(ax, 'x');
furnish(ax, style, 'Liquid water path (g m^{-2})', 'Effective emissivity (1 = black)', ...
    '(b) Emissivity rises with water and saturates');
legend(ax, [median_line; rt_lines], [{'scenes: median and middle 50%'}; compose('libRadtran, N_d = %g cm^{-3}', rt.nd_cm3(:))], ...
    'Location', 'southeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


%% ----- axis labels, title and styling shared by the panels -----
function furnish(ax, style, x_label, y_label, panel_title)

set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', 'Layer', 'bottom', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, 'XGrid', 'on', 'YGrid', 'on', ...
    'GridColor', style.color.grid, 'GridAlpha', 1, 'XMinorGrid', 'off');
xlabel(ax, x_label, 'FontSize', style.font.label);
ylabel(ax, y_label, 'FontSize', style.font.label);
title(ax, panel_title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

end
