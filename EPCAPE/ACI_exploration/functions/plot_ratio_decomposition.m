%% Dot-and-whisker chart of the factors that make up a ratio of two retrievals
%
% DESCRIPTION:
%   A ratio of two retrievals, R = r_1 / r_2, can be written as a product
%   of factors, R = F_1 * F_2 * ... (ln R = sum of the ln F_k). This chart
%   shows, for each factor, how it is distributed over the samples: the
%   median (dot), the 25th-75th percentiles (thick bar) and the 5th-95th
%   percentiles (thin line). The x-axis is logarithmic, so a factor of 0.8
%   and its inverse 1.25 lie the same distance from 1. One row per factor,
%   and one marker per set of samples (for example 1-min samples and
%   30-min scenes), offset vertically.
%
% INPUTS:
%   terms     - struct array, one element per row (top to bottom), fields
%       label     text at the left of the row
%       values    1 x n_sets cell; values{s} = natural logarithm of the
%                 factor for every sample of set s (NaN = missing)
%   set_names - 1 x n_sets cell of legend names (at most 2 sets)
%   x_lims    - [low high] of the factor axis
%   style     - aci_plot_style()
%   png_path  - where to save the figure
%
% DEPENDENCIES: new_figure.m (EPCAPE/supersaturation/functions), apply_nice_log_ticks.m
%
% By Andrew John Buggee, with help from Claude
%%

function plot_ratio_decomposition(terms, set_names, x_lims, style, png_path)

n_terms = numel(terms);
n_sets = numel(set_names);
% grey and green, so that blue and orange keep meaning MICROBASE and MFRSR in the
% other figures of the comparison script (fixed order, never cycled)
set_color = [style.color.inkSoft; style.color.green];
offset = [0.14, -0.14];                                % vertical offset of the two sets
if n_sets == 1
    offset = 0;
end

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 7.2, 0.62 * n_terms + 1.1]);
ax = axes(fig);
hold(ax, 'on');
set(ax, 'XScale', 'log');

xline(ax, 1, '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);

handles = gobjects(1, n_sets);
for tt = 1:n_terms
    y_row = n_terms - tt + 1;                          % first term at the top
    for ss = 1:n_sets
        v = terms(tt).values{ss};
        v = v(isfinite(v));
        if isempty(v)
            continue
        end
        p = exp(prctile(v, [5 25 50 75 95]));          % percentiles of the factor itself
        y = y_row + offset(ss);
        plot(ax, p([1 5]), [y y], '-', 'Color', set_color(ss, :), 'LineWidth', 1.0);
        plot(ax, p([2 4]), [y y], '-', 'Color', set_color(ss, :), 'LineWidth', 4.0);
        handles(ss) = plot(ax, p(3), y, 'o', 'MarkerFaceColor', set_color(ss, :), ...
            'MarkerEdgeColor', 'w', 'MarkerSize', style.marker.bin + 1);
        text(ax, p(5) * 1.03, y, sprintf('median %.2f', p(3)), 'FontSize', style.font.note, ...
            'Color', style.color.ink, 'VerticalAlignment', 'middle');
    end
end

xlim(ax, x_lims);
ylim(ax, [0.4, n_terms + 0.6]);
set(ax, 'YTick', 1:n_terms, 'YTickLabel', flip({terms.label}), 'TickLabelInterpreter', 'tex', ...
    'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, ...
    'XGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'top');
apply_nice_log_ticks(ax, 'x');
xlabel(ax, 'factor (log scale; 1 = no difference)', 'FontSize', style.font.label);
legend(ax, handles, set_names, 'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);
text(ax, 0, 1.02, 'dot = median, thick bar = 25th-75th percentile, thin line = 5th-95th percentile', ...
    'Units', 'normalized', 'FontSize', style.font.note, 'Color', style.color.inkSoft, ...
    'VerticalAlignment', 'bottom');

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
