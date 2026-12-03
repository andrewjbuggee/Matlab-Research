%% Figure: how many cloud scenes survive each filter, and when in the year they occur
%
% DESCRIPTION:
%   Two panels.
%   (a) Hours of data left after each cloud-scene filter, in the order the
%       filters are applied (find_cloud_scenes.m). The label of each bar
%       gives the hours left and the percentage that this filter removed
%       from what the previous filters left.
%   (b) Hours of cloud scenes in each calendar month (local time), counted
%       from the scene windows: all scenes, the scenes that also have a
%       Pier CCN measurement, and the scenes that also have an NDROP
%       droplet number. The CCN counter came online on 23 May 2023, which
%       is why the early months have scenes but no CCN.
%
% INPUTS:
%   cascade  - table from find_cloud_scenes.m
%   W        - scene-window timetable from build_scene_windows.m, with the
%              added column ccn_sel_cm3 (the CCN at the chosen setpoint)
%   S        - settings struct (uses averageWindow_min)
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_scene_inventory(cascade, W, S, style, png_path)


% -------------------------------------------------------------------
% ------------------- Short names for the filters -------------------
% -------------------------------------------------------------------

filter_keys   = ["daytime" "validSW" "lwp" "noPrecip" "singleLayer" "liquid" "persistence" "overcast" "coupled"];
filter_labels = ["Daytime" "Valid SW measurement" "LWP in range" "No rain nearby in time" ...
                 "Single cloud layer" "Liquid (low cloud)" "Cloud persists overhead" ...
                 "Overcast sky dome" "Coupled to the surface"];

n_filters = height(cascade);
bar_labels = strings(n_filters, 1);
for ff = 1:n_filters
    match = filter_keys == cascade.filter(ff);
    if any(match)
        bar_labels(ff) = filter_labels(match);
    else
        bar_labels(ff) = cascade.filter(ff);               % a filter this function does not know
    end
end



% -------------------------------------------------------------------
% ---------------- (a) hours left after each filter -----------------
% -------------------------------------------------------------------

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 11 4.3]);

ax1 = axes(fig, 'Units', 'normalized', 'Position', [0.165 0.14 0.30 0.76]);
hold(ax1, 'on');

barh(ax1, 1:n_filters, cascade.hours_left, 0.62, 'FaceColor', style.color.blue, 'EdgeColor', 'none');

for ff = 1:n_filters
    text(ax1, cascade.hours_left(ff), ff, sprintf('  %.0f h  (-%.0f%%)', cascade.hours_left(ff), cascade.removed_pct(ff)), ...
        'FontSize', style.font.note, 'Color', style.color.ink, 'VerticalAlignment', 'middle');
end

set(ax1, 'YDir', 'reverse', 'YTick', 1:n_filters, 'YTickLabel', bar_labels, ...
    'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, 'TickLength', [0.01 0.01]);
xlim(ax1, [0, 1.45 * max(cascade.hours_left)]);            % room for the labels
ylim(ax1, [0.4, n_filters + 0.6]);
xlabel(ax1, 'Hours left after this filter', 'FontSize', style.font.label);
title(ax1, '(a) What each filter removes', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);



% -------------------------------------------------------------------
% ---------------- (b) scene hours in each month --------------------
% -------------------------------------------------------------------

hours_per_window = S.averageWindow_min / 60;

% the calendar months of the campaign, in local time
first_month = dateshift(min(W.local_day), 'start', 'month');
last_month  = dateshift(max(W.local_day), 'start', 'month');
months_list = (first_month:calmonths(1):last_month)';
n_months = numel(months_list);

month_of_window = dateshift(W.local_day, 'start', 'month');

has_ccn = isfinite(W.ccn_sel_cm3);
has_nd  = isfinite(W.nd_cm3);

scene_hours = zeros(n_months, 3);                          % all | with CCN | with N_d
for mm = 1:n_months
    in_month = month_of_window == months_list(mm);
    scene_hours(mm, 1) = nnz(in_month) * hours_per_window;
    scene_hours(mm, 2) = nnz(in_month & has_ccn) * hours_per_window;
    scene_hours(mm, 3) = nnz(in_month & has_nd) * hours_per_window;
end

ax2 = axes(fig, 'Units', 'normalized', 'Position', [0.56 0.14 0.42 0.76]);
hold(ax2, 'on');

b = bar(ax2, 1:n_months, scene_hours, 'grouped', 'EdgeColor', 'none', 'BarWidth', 0.85);
b(1).FaceColor = style.color.blue;
b(2).FaceColor = style.color.orange;
b(3).FaceColor = style.color.green;

% month labels: the year is written under January and under the first month
month_labels = string(months_list, 'MMM');
show_year = month(months_list) == 1 | (1:n_months)' == 1;
month_labels(show_year) = month_labels(show_year) + "\newline" + string(months_list(show_year), 'yyyy');

set(ax2, 'XTick', 1:n_months, 'XTickLabel', month_labels, 'FontSize', style.font.tick, ...
    'TickDir', 'out', 'Box', 'off', 'XColor', style.color.ink, 'YColor', style.color.ink, ...
    'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'bottom', 'TickLength', [0.006 0.006]);
xlim(ax2, [0.4, n_months + 0.6]);
ylabel(ax2, 'Hours of cloud scenes', 'FontSize', style.font.label);
title(ax2, '(b) When the cloud scenes occur (local time)', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

legend(ax2, b, {'all cloud scenes', 'with Pier CCN', 'with NDROP N_d'}, ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);



% -------------------------------------------------------------------
% ------------------------------ Save -------------------------------
% -------------------------------------------------------------------

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);


end
