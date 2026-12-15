%% Four panels comparing the radar-ceilometer cloud boundaries with the radiosondes launched into the scenes
%
% DESCRIPTION:
%   (a) ceilometer cloud base minus the radiosonde's saturation base, and
%       minus the lifting condensation level of the surface air;
%   (b) radar cloud top minus the radiosonde's saturated-layer top, and
%       minus the base of the sonde's capping inversion;
%   (c) the radar-ceilometer cloud depth against the radiosonde cloud depth;
%   (d) the adiabaticity f_ad from each depth against the liquid water path.
%   Numbers are written under the titles, never inside the plot area.
%
% INPUTS:
%   P - struct of column vectors (one element per sonde inside a scene), m unless noted:
%       ceil_base, sonde_base, lcl, radar_top, sonde_top, inv_base,
%       depth_rc (radar top - ceilometer base), depth_sonde,
%       lwp_gm2, fad_rc, fad_sonde (f_ad from the two depths, same Gamma_ad)
%       label_sonde   text naming the sonde boundaries, e.g. 'sonde RH >= 98 %'
%   style    - aci_plot_style()
%   png_path - where to save the figure
%
% DEPENDENCIES: new_figure.m (EPCAPE/supersaturation/functions), apply_nice_log_ticks.m
%
% By Andrew John Buggee, with help from Claude
%%

function plot_sonde_depth_check(P, style, png_path)

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 8.4 7.8]);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
col1 = style.color.blue;  col2 = style.color.orange;
med = @(x) median(x, 'omitnan');
nok = @(x) nnz(isfinite(x));


% ----- (a) cloud base -----
ax = nexttile(layout);  hold(ax, 'on');
d1 = P.ceil_base - P.sonde_base;  d2 = P.ceil_base - P.lcl;
edges = -100:20:400;
histogram(ax, min(max(d1, edges(1)), edges(end)), edges, 'FaceColor', col1, 'FaceAlpha', 0.7, 'EdgeColor', 'w');
histogram(ax, min(max(d2, edges(1)), edges(end)), edges, 'FaceColor', col2, 'FaceAlpha', 0.5, 'EdgeColor', 'w');
xline(ax, 0, '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);
finish(ax, style);
xlabel(ax, 'ceilometer base minus reference (m)', 'FontSize', style.font.label);
ylabel(ax, 'scenes with a sonde', 'FontSize', style.font.label);
title(ax, '(a) Cloud base', 'FontSize', style.font.title, 'Color', style.color.ink);
subtitle(ax, {sprintf('blue: minus %s base, median %+.0f m (n %d)', P.label_sonde, med(d1), nok(d1)), ...
    sprintf('orange: minus surface LCL, median %+.0f m (n %d)', med(d2), nok(d2))}, ...
    'FontSize', style.font.note, 'Color', style.color.ink);


% ----- (b) cloud top -----
ax = nexttile(layout);  hold(ax, 'on');
d1 = P.radar_top - P.sonde_top;  d2 = P.radar_top - P.inv_base;
edges = -200:20:200;
histogram(ax, min(max(d1, edges(1)), edges(end)), edges, 'FaceColor', col1, 'FaceAlpha', 0.7, 'EdgeColor', 'w');
histogram(ax, min(max(d2, edges(1)), edges(end)), edges, 'FaceColor', col2, 'FaceAlpha', 0.5, 'EdgeColor', 'w');
xline(ax, 0, '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);
finish(ax, style);
xlabel(ax, 'radar top minus reference (m)', 'FontSize', style.font.label);
ylabel(ax, 'scenes with a sonde', 'FontSize', style.font.label);
title(ax, '(b) Cloud top', 'FontSize', style.font.title, 'Color', style.color.ink);
subtitle(ax, {sprintf('blue: minus %s top, median %+.0f m (n %d)', P.label_sonde, med(d1), nok(d1)), ...
    sprintf('orange: minus sonde inversion base, median %+.0f m (n %d)', med(d2), nok(d2))}, ...
    'FontSize', style.font.note, 'Color', style.color.ink);


% ----- (c) cloud depth -----
ax = nexttile(layout);  hold(ax, 'on');  set(ax, 'XScale', 'log', 'YScale', 'log');
ok = isfinite(P.depth_sonde) & isfinite(P.depth_rc) & P.depth_sonde > 0 & P.depth_rc > 0;
scatter(ax, P.depth_sonde(ok), P.depth_rc(ok), 22, 'filled', 'MarkerFaceColor', col1, 'MarkerFaceAlpha', 0.6, ...
    'MarkerEdgeColor', 'none');
lims = [40 900];
plot(ax, lims, lims, '--', 'Color', style.color.ink, 'LineWidth', style.line.reference + 0.2);
xlim(ax, lims);  ylim(ax, lims);  axis(ax, 'square');
finish(ax, style);
xlabel(ax, sprintf('depth from the %s (m)', P.label_sonde), 'FontSize', style.font.label);
ylabel(ax, 'radar top - ceilometer base (m)', 'FontSize', style.font.label);
title(ax, '(c) Cloud depth', 'FontSize', style.font.title, 'Color', style.color.ink);
subtitle(ax, {sprintf('medians %.0f m (sonde) and %.0f m (radar-ceilometer), n %d', med(P.depth_sonde(ok)), ...
    med(P.depth_rc(ok)), nnz(ok)), 'dashed: 1:1'}, 'FontSize', style.font.note, 'Color', style.color.ink);


% ----- (d) f_ad from each depth -----
ax = nexttile(layout);  hold(ax, 'on');  set(ax, 'XScale', 'log', 'YScale', 'log');
h1 = scatter(ax, P.lwp_gm2, P.fad_sonde, 22, 'filled', 'MarkerFaceColor', col1, 'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
h2 = scatter(ax, P.lwp_gm2, P.fad_rc, 22, 'filled', 'MarkerFaceColor', col2, 'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
yline(ax, 1, '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);
ylim(ax, [0.1 10]);
finish(ax, style);
xlabel(ax, 'LWP, MWRRET v2 (g m^{-2})', 'FontSize', style.font.label);
ylabel(ax, 'f_{ad}', 'FontSize', style.font.label);
title(ax, '(d) Adiabaticity from each depth', 'FontSize', style.font.title, 'Color', style.color.ink);
subtitle(ax, {sprintf('blue: sonde depth, median %.2f', med(P.fad_sonde)), ...
    sprintf('orange: radar-ceilometer depth, median %.2f', med(P.fad_rc))}, 'FontSize', style.font.note, 'Color', style.color.ink);
legend(ax, [h1 h2], {'sonde depth', 'radar-ceilometer depth'}, 'Location', 'southwest', 'Box', 'off', ...
    'FontSize', style.font.note, 'TextColor', style.color.ink);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


function finish(ax, style)
set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, ...
    'XGrid', 'on', 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'top');
if strcmp(ax.XScale, 'log'), apply_nice_log_ticks(ax, 'x'); end
if strcmp(ax.YScale, 'log'), apply_nice_log_ticks(ax, 'y'); end
end
