%% Figure: mean adjusted transmittance in a grid of two grouping variables (heat map)
%
% DESCRIPTION:
%   The scenes are split into equal-count groups of one variable (rows, for
%   example thirds of the CCN concentration) and of a second (columns, for
%   example thirds of the droplet number). Each cell shows the mean
%   transmittance of its scenes, after adjustment to a common liquid water
%   path and sun angle, and how many scenes it holds. A lighter cell lets
%   more sunlight through; a darker cell less.
%
%   Reading it: if the row variable matters at a fixed column variable, the
%   cells change along a column; if it only matters THROUGH the column
%   variable, they change along the rows only.
%
%   Cells with fewer than min_count scenes are left grey: a mean of a
%   handful of scenes from one or two days is not worth reading.
%
% INPUTS:
%   T_adjusted - adjusted transmittance of every scene (NaN = not available)
%   row_var    - struct for the row variable: group, edges, name, units
%   col_var    - struct for the column variable: group, edges, name, units
%   min_count  - fewest scenes for a cell to be shown
%   style      - struct from aci_plot_style.m
%   png_path   - where to save the figure (PNG)
%
% OUTPUTS:
%   cells - struct with the n_rows x n_cols matrices mean and n
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: group_names.m, EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function cells = plot_group_heatmap(T_adjusted, row_var, col_var, min_count, style, png_path)


% -------------------------------------------------------------------
% ------------------------ Mean of every cell -----------------------
% -------------------------------------------------------------------

n_rows = numel(row_var.edges) - 1;
n_cols = numel(col_var.edges) - 1;

cells.mean = nan(n_rows, n_cols);
cells.n    = zeros(n_rows, n_cols);

for rr = 1:n_rows
    for cc = 1:n_cols
        in_cell = row_var.group == rr & col_var.group == cc & isfinite(T_adjusted);
        cells.n(rr, cc) = nnz(in_cell);
        if cells.n(rr, cc) >= min_count
            cells.mean(rr, cc) = mean(T_adjusted(in_cell));
        end
    end
end



% -------------------------------------------------------------------
% ----------------------------- Draw --------------------------------
% -------------------------------------------------------------------

% one hue, dark = low transmittance, light = high transmittance
n_colors = 64;
dark  = style.color.ordinal3(3, :);
light = [0.90 0.94 0.99];
color_map = dark + (light - dark) .* linspace(0, 1, n_colors)';

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 6.4 4.6]);
ax = axes(fig);
hold(ax, 'on');

color_limits = [min(cells.mean(:)), max(cells.mean(:))];
if ~all(isfinite(color_limits)) || diff(color_limits) <= 0
    color_limits = [0 1];                                  % nothing, or one value, to show
end

for rr = 1:n_rows
    for cc = 1:n_cols

        if isfinite(cells.mean(rr, cc))
            fraction = (cells.mean(rr, cc) - color_limits(1)) / diff(color_limits);
            face = color_map(1 + round(fraction * (n_colors - 1)), :);
            label = sprintf('%.3f\nn = %d', cells.mean(rr, cc), cells.n(rr, cc));
        else
            face = style.color.band;
            label = sprintf('n = %d', cells.n(rr, cc));
        end

        % a white gap between the cells
        rectangle(ax, 'Position', [cc - 0.48, rr - 0.48, 0.96, 0.96], 'FaceColor', face, 'EdgeColor', 'none');

        % dark text on light cells, white text on dark cells
        luminance = 0.2126 * face(1) + 0.7152 * face(2) + 0.0722 * face(3);
        if luminance > 0.55
            text_color = style.color.ink;
        else
            text_color = [1 1 1];
        end
        text(ax, cc, rr, label, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', style.font.label, 'Color', text_color);

    end
end

[row_names, row_split] = group_names(n_rows, style);
[col_names, col_split] = group_names(n_cols, style);
row_labels = strings(n_rows, 1);
col_labels = strings(n_cols, 1);
for rr = 1:n_rows
    row_labels(rr) = sprintf('%s\\newline%.0f - %.0f', row_names(rr), row_var.edges(rr), row_var.edges(rr + 1));
end
for cc = 1:n_cols
    col_labels(cc) = sprintf('%s\\newline%.0f - %.0f', col_names(cc), col_var.edges(cc), col_var.edges(cc + 1));
end

set(ax, 'XTick', 1:n_cols, 'XTickLabel', col_labels, 'YTick', 1:n_rows, 'YTickLabel', row_labels, ...
    'YDir', 'normal', 'FontSize', style.font.tick, 'TickLength', [0 0], 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, 'DataAspectRatio', [1 1 1]);
xlim(ax, [0.5, n_cols + 0.5]);
ylim(ax, [0.5, n_rows + 0.5]);
capitalize = @(word) upper(extractBefore(word, 2)) + extractAfter(word, 1);
xlabel(ax, sprintf('%s of %s (%s)', capitalize(col_split), col_var.name, col_var.units), 'FontSize', style.font.label);
ylabel(ax, sprintf('%s of %s (%s)', capitalize(row_split), row_var.name, row_var.units), 'FontSize', style.font.label);
title(ax, 'Mean adjusted T_{SW} in each cell', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

colormap(ax, color_map);
clim(ax, color_limits);
cb = colorbar(ax);
cb.Label.String = 'Adjusted T_{SW}  (dark = less sunlight transmitted)';
cb.Label.FontSize = style.font.label;
cb.FontSize = style.font.tick;
cb.Color = style.color.ink;
cb.Box = 'off';

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);


end
