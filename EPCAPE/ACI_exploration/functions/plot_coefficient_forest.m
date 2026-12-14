%% Forest plot: one fitted coefficient under several model variants, for up to three predictors
%
% DESCRIPTION:
%   One row per model variant (top to bottom). In each row, one marker per
%   series (for example CCN, accumulation-mode number, Aitken-mode number)
%   shows the estimate, with a horizontal line for its confidence interval;
%   the series are offset vertically within the row. Vertical reference
%   lines mark values of interest (0 = no effect; the largest value the
%   Twomey effect allows). Colors are fixed per series, never cycled.
%
% INPUTS:
%   rows       - struct array, one element per variant, with the fields
%       label     text at the left of the row
%       est       1 x n_series estimates (NaN = not fitted)
%       ci        n_series x 2 intervals
%   series     - 1 x n_series cell of legend names (at most 3)
%   refs       - struct array of reference lines with fields x, label, style ('-', '--', ':')
%   x_lims     - [low high] of the coefficient axis
%   x_label    - axis label
%   style      - aci_plot_style()
%   png_path   - where to save the figure
%
% DEPENDENCIES: new_figure.m (EPCAPE/supersaturation/functions)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_coefficient_forest(rows, series, refs, x_lims, x_label, style, png_path)

n_rows = numel(rows);
n_series = numel(series);
% blue, orange, then grey for a control; fixed order
series_color = [style.color.blue; style.color.orange; 0.55 0.55 0.53];
offset = linspace(0.22, -0.22, n_series);
if n_series == 1
    offset = 0;
end

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 7.6, 0.55 * n_rows + 1.5]);
ax = axes(fig);
hold(ax, 'on');

% reference lines first, so the data lie on top
for rr = 1:numel(refs)
    xline(ax, refs(rr).x, refs(rr).style, refs(rr).label, 'Color', style.color.reference, ...
        'LineWidth', style.line.reference, 'FontSize', style.font.note, 'LabelVerticalAlignment', 'top', ...
        'LabelOrientation', 'horizontal', 'HandleVisibility', 'off');
end

handles = gobjects(1, n_series);
for kk = 1:n_rows
    y_row = n_rows - kk + 1;                      % first variant at the top
    for ss = 1:n_series
        est = rows(kk).est(ss);
        if ~isfinite(est)
            continue
        end
        ci = rows(kk).ci(ss, :);
        y = y_row + offset(ss);
        plot(ax, ci, [y y], '-', 'Color', series_color(ss, :), 'LineWidth', 1.6, 'HandleVisibility', 'off');
        handles(ss) = plot(ax, est, y, 'o', 'MarkerFaceColor', series_color(ss, :), 'MarkerEdgeColor', 'w', ...
            'MarkerSize', style.marker.bin + 1);
    end
end

xlim(ax, x_lims);
ylim(ax, [0.4, n_rows + 0.8]);
set(ax, 'YTick', 1:n_rows, 'YTickLabel', flip({rows.label}), 'TickLabelInterpreter', 'tex', ...
    'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, ...
    'XGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'top');
xlabel(ax, x_label, 'FontSize', style.font.label);
valid = isgraphics(handles);
legend(ax, handles(valid), series(valid), 'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);
subtitle(ax, 'dot = estimate, line = 95 % day-block bootstrap interval', 'FontSize', style.font.note, ...
    'Color', style.color.inkSoft);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
