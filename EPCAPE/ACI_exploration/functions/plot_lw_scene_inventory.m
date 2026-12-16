%% Figure: how many longwave cloud scenes survive each filter, when they occur, and how thick they are
%
% DESCRIPTION:
%   The longwave version of plot_scene_inventory.m, with three panels.
%   (a) Hours of data left after each filter (find_cloud_scenes_lw.m), with
%       the percentage that the filter removed from what the earlier ones left.
%   (b) Hours of cloud scenes per calendar month, split into night, low sun
%       and day.
%   (c) Hours of cloud scenes in each class of liquid water path, with the
%       same split. Only the first class can show a droplet-size effect in
%       the longwave.
%
% INPUTS:
%   cascade     - table from find_cloud_scenes_lw.m
%   W           - scene table from build_scene_windows_lw.m
%   class_edges_gm2 - edges of the LWP classes (g m-2)
%   class_names - string array, one name per class
%   S           - settings struct (uses averageWindow_min)
%   style       - struct from aci_plot_style.m
%   png_path    - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_lw_scene_inventory(cascade, W, class_edges_gm2, class_names, S, style, png_path)

filter_keys   = ["daytime" "validLW" "lwp" "noPrecip" "singleLayer" "liquid" "persistence" "coupled"];
filter_labels = ["Daytime" "Valid LW measurement" "Cloudy, with an LWP" "No rain nearby in time" ...
                 "Single cloud layer" "Liquid (low cloud)" "Cloud overhead without a gap" "Coupled to the surface"];

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 13.2 4.3]);


% ---------------------------------------------------------------------
% ----------------- (a) hours left after each filter ------------------
% ---------------------------------------------------------------------

n_filters  = height(cascade);
bar_labels = cascade.filter;
for ff = 1:n_filters
    match = filter_keys == cascade.filter(ff);
    if any(match), bar_labels(ff) = filter_labels(match); end
end

ax = axes(fig, 'Units', 'normalized', 'Position', [0.165 0.15 0.21 0.74]);
hold(ax, 'on');
barh(ax, 1:n_filters, cascade.hours_left, 0.62, 'FaceColor', style.color.blue, 'EdgeColor', 'none');
for ff = 1:n_filters
    text(ax, cascade.hours_left(ff), ff, sprintf('  %.0f h  (-%.0f%%)', cascade.hours_left(ff), cascade.removed_pct(ff)), ...
        'FontSize', style.font.note, 'Color', style.color.ink, 'VerticalAlignment', 'middle');
end
set(ax, 'YDir', 'reverse', 'YTick', 1:n_filters, 'YTickLabel', bar_labels);
xlim(ax, [0, 1.5 * max(cascade.hours_left)]);
ylim(ax, [0.4, n_filters + 0.6]);
furnish(ax, style, 'Hours left after this filter', '', '(a) What each filter removes', false);


% ---------------------------------------------------------------------
% ------------------------ The split by sun ---------------------------
% ---------------------------------------------------------------------

hours_per_scene = S.averageWindow_min / 60;
sun_class  = [W.is_night, ~W.is_night & ~W.is_day, W.is_day];           % night | low sun | day
sun_labels = {'night', 'low sun', 'day'};
sun_colors = style.color.ordinal3([3 2 1], :);                          % dark = night, light = day


% ---------------------------------------------------------------------
% -------------------- (b) scene hours per month ----------------------
% ---------------------------------------------------------------------

month_of_scene = dateshift(W.block_day, 'start', 'month');
months_list = (min(month_of_scene):calmonths(1):max(month_of_scene))';
n_months = numel(months_list);

hours_by_month = zeros(n_months, 3);
for mm = 1:n_months
    hours_by_month(mm, :) = sum(sun_class(month_of_scene == months_list(mm), :), 1) * hours_per_scene;
end

ax = axes(fig, 'Units', 'normalized', 'Position', [0.435 0.15 0.31 0.74]);
hold(ax, 'on');
b = bar(ax, 1:n_months, hours_by_month, 'stacked', 'EdgeColor', 'w', 'LineWidth', 0.8, 'BarWidth', 0.75);
for ss = 1:3, b(ss).FaceColor = sun_colors(ss, :); end

month_labels = string(months_list, 'MMM');
show_year = month(months_list) == 1 | (1:n_months)' == 1;               % the year under January and the first month
month_labels(show_year) = month_labels(show_year) + "\newline" + string(months_list(show_year), 'yyyy');
set(ax, 'XTick', 1:n_months, 'XTickLabel', month_labels, 'XTickLabelRotation', 0);
xlim(ax, [0.4, n_months + 0.6]);
furnish(ax, style, '', 'Hours of cloud scenes', '(b) When the cloud scenes occur', true);
legend(ax, b, sun_labels, 'Location', 'northeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% ---------------------------------------------------------------------
% ------------- (c) scene hours per liquid water path class -----------
% ---------------------------------------------------------------------

n_classes = numel(class_names);
hours_by_class = zeros(n_classes, 3);
tick_labels = strings(n_classes, 1);
for cc = 1:n_classes
    in_class = W.lwp_gm2 > class_edges_gm2(cc) & W.lwp_gm2 <= class_edges_gm2(cc + 1);
    hours_by_class(cc, :) = sum(sun_class(in_class, :), 1) * hours_per_scene;
    tick_labels(cc) = class_names(cc) + "\newline" + sprintf('%g-%g', class_edges_gm2(cc), class_edges_gm2(cc + 1));
end

ax = axes(fig, 'Units', 'normalized', 'Position', [0.80 0.15 0.19 0.74]);
hold(ax, 'on');
b = bar(ax, 1:n_classes, hours_by_class, 'stacked', 'EdgeColor', 'w', 'LineWidth', 0.8, 'BarWidth', 0.6);
for ss = 1:3, b(ss).FaceColor = sun_colors(ss, :); end
for cc = 1:n_classes
    text(ax, cc, sum(hours_by_class(cc, :)), sprintf('%.0f h', sum(hours_by_class(cc, :))), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', style.font.note, 'Color', style.color.ink);
end
set(ax, 'XTick', 1:n_classes, 'XTickLabel', tick_labels);
xlim(ax, [0.4, n_classes + 0.6]);
ylim(ax, [0, 1.12 * max(sum(hours_by_class, 2))]);
furnish(ax, style, 'Liquid water path (g m^{-2})', '', '(c) How thick they are', true);


exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


%% ----- axis labels, title and styling shared by the panels -----
function furnish(ax, style, x_label, y_label, panel_title, y_grid)

set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', 'Layer', 'bottom', 'TickLength', [0.008 0.008], ...
    'XColor', style.color.ink, 'YColor', style.color.ink, 'GridColor', style.color.grid, 'GridAlpha', 1);
if y_grid, ax.YGrid = 'on'; end
xlabel(ax, x_label, 'FontSize', style.font.label);
ylabel(ax, y_label, 'FontSize', style.font.label);
title(ax, panel_title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

end
