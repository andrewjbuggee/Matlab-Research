%% Figure: the residual of a fit through the year, the aerosol, and the fit without each month
%
% DESCRIPTION:
%   Shows whether certain periods dominate a fitted aerosol response.
%   (a) The residual (observation minus model, with the aerosol left out of
%       the model) of every scene as a grey dot and the mean of every day as
%       a filled circle. If the aerosol mattered, the daily residuals would
%       rise and fall with panel (b).
%   (b) The daily mean of the logarithm of the aerosol number, after the
%       same predictors have been taken out of it (the part of the aerosol
%       that the regression uses).
%   (c) The aerosol coefficient when each month is left out in turn, with the
%       value and the confidence interval of the fit to all scenes as a line
%       and a band.
%
% INPUTS:
%   series   - struct with the fields
%                time           datetime of every scene
%                day            day block of every scene (datetime)
%                residual_Wm2   residual of every scene (W m-2; NaN = not in the fit)
%                aerosol_part   ln(aerosol) with the other predictors taken out (-)
%                r_days         correlation of the daily means of the two
%   months   - table from leave_one_group_out.m; label = first day of the month
%   full     - struct: estimate, ci ([low high]) of the fit to all scenes
%   labels   - struct: aerosol (name for panel b), scenes (what the scenes are)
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

function plot_residual_time_series(series, months, full, labels, style, png_path)

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 11.5 7.4]);
layout = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

used = isfinite(series.residual_Wm2) & isfinite(series.aerosol_part);
[~, ~, day_index] = unique(series.day(used));
daily_residual = accumarray(day_index, series.residual_Wm2(used), [], @mean);
daily_aerosol  = accumarray(day_index, series.aerosol_part(used), [], @mean);

% a daily mean is drawn at the mean time of the scenes behind it
t_start    = min(series.time);
daily_time = t_start + hours(accumarray(day_index, hours(series.time(used) - t_start), [], @mean));

% the same time axis in all panels: whole months
t_limits = [dateshift(min(series.time), 'start', 'month'), dateshift(max(series.time), 'start', 'month') + calmonths(1)];
month_ticks = t_limits(1):calmonths(1):t_limits(2);


% ---------------------------------------------------------------------
% ------------------- (a) residual of the longwave --------------------
% ---------------------------------------------------------------------

ax1 = nexttile(layout);
hold(ax1, 'on');
plot(ax1, t_limits, [0 0], '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);
scatter(ax1, series.time(used), series.residual_Wm2(used), style.marker.point, [0.72 0.72 0.71], 'filled');
scatter(ax1, daily_time, daily_residual, 26, style.color.blue, 'filled', 'MarkerEdgeColor', 'w');
extremes_Wm2 = [min(series.residual_Wm2(used)), max(series.residual_Wm2(used))];      % every scene is shown
ylim(ax1, extremes_Wm2 + [-0.05 0.05] * diff(extremes_Wm2));
furnish(ax1, style, 'W m^{-2}', "(a) LW down, observation minus the model without aerosol (" + labels.scenes + "): scenes (grey) and daily means (blue)", ...
    t_limits, month_ticks);
set(ax1, 'XTickLabel', []);


% ---------------------------------------------------------------------
% --------------------------- (b) aerosol -----------------------------
% ---------------------------------------------------------------------

ax2 = nexttile(layout);
hold(ax2, 'on');
plot(ax2, t_limits, [0 0], '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);
scatter(ax2, daily_time, daily_aerosol, 26, style.color.orange, 'filled', 'MarkerEdgeColor', 'w');
furnish(ax2, style, 'natural-log units', "(b) " + labels.aerosol + ", with the same predictors taken out: daily means" + ...
    sprintf('   (correlation with the daily means in (a): %+.2f)', series.r_days), t_limits, month_ticks);
set(ax2, 'XTickLabel', []);


% ---------------------------------------------------------------------
% ------------ (c) the coefficient without each month -----------------
% ---------------------------------------------------------------------

ax3 = nexttile(layout);
hold(ax3, 'on');
patch(ax3, t_limits([1 2 2 1]), full.ci([1 1 2 2]), style.color.band, 'EdgeColor', 'none');
plot(ax3, t_limits, [0 0], '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);
plot(ax3, t_limits, full.estimate * [1 1], '--', 'Color', style.color.blue, 'LineWidth', 1.4);
mid_month = months.label + days(15);
plot(ax3, mid_month, months.estimate, 'o', 'MarkerFaceColor', style.color.blue, 'MarkerEdgeColor', 'w', 'MarkerSize', style.marker.bin + 2);
for mm = 1:height(months)
    text(ax3, mid_month(mm), full.ci(1) - 0.10 * diff(full.ci), sprintf('%d', months.n_left_out(mm)), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', 'FontSize', style.font.note, 'Color', style.color.inkSoft);
end
ylim(ax3, full.ci + [-0.35 0.12] * diff(full.ci));
furnish(ax3, style, 'W m^{-2} per unit ln aerosol', ...
    '(c) Aerosol coefficient without each month (circles) and with all (dashed; band: 95% interval). Numbers: scenes left out', ...
    t_limits, month_ticks);


exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


%% ----- axis labels, title and styling shared by the panels -----
function furnish(ax, style, y_label, panel_title, t_limits, month_ticks)

set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', 'Layer', 'bottom', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, 'XGrid', 'on', 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1);
xlim(ax, t_limits);
set(ax, 'XTick', month_ticks);
xtickformat(ax, 'MMM yyyy');
ylabel(ax, y_label, 'FontSize', style.font.label);
title(ax, panel_title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink, ...
    'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);

end
