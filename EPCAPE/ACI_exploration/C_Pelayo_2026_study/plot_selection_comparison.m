%% Figure: the NDROP data selection of the ACI exploration (ver2) next to the rebuild of Pelayo et al.
%
% DESCRIPTION:
%   Modelled on Figure 1 of the ACI exploration (plot_scene_inventory.m), for two selections
%   at once. Three panels:
%   (a) ver2: hours of data left after each cloud-scene filter, then after the three steps
%       that decide which minutes stand behind the NDROP-vs-CCN fit (the window is kept, it
%       gets an NDROP value, it has a CCN value). Each label gives the hours left and the
%       percentage that step removed from what the steps before it left.
%   (b) the same for the rebuild of Pelayo et al.: NDROP retrievals of any QC, their screen
%       one condition at a time, then the 2-h windows with a CCN value. The first bar is
%       already a selection: NDROP retrieves only under daytime, overcast, single-layer cloud.
%   (c) in which months (local time) the NDROP minutes behind each CCN fit lie, and how many
%       minutes stand behind both fits.
%   Hours are minutes of the 1-min grid / 60; for the rebuild, a minute counts when at least
%   one of its 20-s NDROP samples passes.
%
% INPUTS:
%   cascV, cascP - tables with the columns step, hours_left, removed_pct (one row per step)
%   monthly      - table with the columns month (datetime, first of the month, local time),
%                  ver2_h, pelayo_h, both_h (hours)
%   legendText   - 1 x 3 cell: legend entries for the three bars of (c)
%   style        - struct from aci_plot_style.m (../functions)
%   png_path     - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_selection_comparison(cascV, cascP, monthly, legendText, style, png_path)

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 12 8.2]);


% -------------------------------------------------------------------
% ----------- (a) and (b): hours left after each step ---------------
% -------------------------------------------------------------------

draw_cascade(axes(fig, 'Units', 'normalized', 'Position', [0.215 0.53 0.255 0.41]), cascV, style.color.blue, ...
    '(a) ACI exploration ver2: 30-min scenes', style);
draw_cascade(axes(fig, 'Units', 'normalized', 'Position', [0.705 0.53 0.255 0.41]), cascP, style.color.orange, ...
    '(b) Pelayo et al., rebuilt: 2-h windows', style);


% -------------------------------------------------------------------
% ------- (c) the months of the NDROP data behind each CCN fit ------
% -------------------------------------------------------------------

ax = axes(fig, 'Units', 'normalized', 'Position', [0.07 0.08 0.89 0.33]);
hold(ax, 'on');

n_months = height(monthly);
b = bar(ax, 1:n_months, [monthly.ver2_h, monthly.pelayo_h, monthly.both_h], 'grouped', 'EdgeColor', 'none', 'BarWidth', 0.85);
b(1).FaceColor = style.color.blue;
b(2).FaceColor = style.color.orange;
b(3).FaceColor = style.color.green;

% month labels; the year under January and under the first month
labels = string(monthly.month, 'MMM');
show_year = month(monthly.month) == 1 | (1:n_months)' == 1;
labels(show_year) = labels(show_year) + "\newline" + string(monthly.month(show_year), 'yyyy');

set(ax, 'XTick', 1:n_months, 'XTickLabel', labels, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, 'YGrid', 'on', 'GridColor', style.color.grid, ...
    'GridAlpha', 1, 'Layer', 'bottom', 'TickLength', [0.006 0.006]);
xlim(ax, [0.4, n_months + 0.6]);
ylabel(ax, 'Hours of NDROP data', 'FontSize', style.font.label);
title(ax, '(c) When the NDROP data behind each CCN fit occur (local time)', 'FontSize', style.font.title, ...
    'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, b, legendText, 'Location', 'northeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


function draw_cascade(ax, casc, color, panel_title, style)
% horizontal bars of the hours left after each step, labelled with hours and percent removed
hold(ax, 'on');
n = height(casc);
barh(ax, 1:n, casc.hours_left, 0.62, 'FaceColor', color, 'EdgeColor', 'none');
for ss = 1:n
    if isnan(casc.removed_pct(ss))                         % first step with nothing before it: hours only
        label = sprintf('  %.0f h', casc.hours_left(ss));
    else
        label = sprintf('  %.0f h  (-%.0f%%)', casc.hours_left(ss), casc.removed_pct(ss));
    end
    text(ax, casc.hours_left(ss), ss, label, ...
        'FontSize', style.font.note, 'Color', style.color.ink, 'VerticalAlignment', 'middle');
end
set(ax, 'YDir', 'reverse', 'YTick', 1:n, 'YTickLabel', casc.step, 'FontSize', style.font.tick, 'TickDir', 'out', ...
    'Box', 'off', 'XColor', style.color.ink, 'YColor', style.color.ink, 'TickLength', [0.01 0.01]);
xlim(ax, [0, 1.5 * max(casc.hours_left)]);                 % room for the labels
ylim(ax, [0.4, n + 0.6]);
xlabel(ax, 'Hours left after this step', 'FontSize', style.font.label);
title(ax, panel_title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
end
