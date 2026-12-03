%% Figure: histograms of the cloud-scene variables (one panel per variable)
%
% DESCRIPTION:
%   Small multiples: one histogram per variable of the scene-window table,
%   to show the range of conditions the analysis covers. Concentrations and
%   the optical depth are binned in equal steps of the logarithm, because
%   they are skewed and the analysis works with their logarithms. A dashed
%   line marks the median.
%
% INPUTS:
%   panels   - struct array, one element per panel, with the fields
%                values     numeric vector (NaN = missing)
%                label      x-axis label, with units
%                log_scale  true = logarithmic bins and axis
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

function plot_scene_distributions(panels, style, png_path)

n_panels = numel(panels);
n_cols = 4;
n_rows = ceil(n_panels / n_cols);
n_bins = 24;

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 11.5, 2.75 * n_rows]);
layout = tiledlayout(fig, n_rows, n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');

for pp = 1:n_panels

    values = panels(pp).values(:);
    values = values(isfinite(values));
    if panels(pp).log_scale
        values = values(values > 0);
    end

    ax = nexttile(layout);
    hold(ax, 'on');

    if isempty(values)
        text(ax, 0.5, 0.5, 'no data', 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
            'FontSize', style.font.note, 'Color', style.color.inkSoft);
        xlabel(ax, panels(pp).label, 'FontSize', style.font.label);
        continue
    end

    % bin edges between the 0.5th and 99.5th percentiles, so that one
    % extreme window does not squeeze the rest into a few bins
    limits = prctile(values, [0.5 99.5]);
    if panels(pp).log_scale
        edges = logspace(log10(limits(1)), log10(limits(2)), n_bins + 1);
    else
        edges = linspace(limits(1), limits(2), n_bins + 1);
    end

    histogram(ax, values, edges, 'FaceColor', style.color.blue, 'EdgeColor', 'w', 'FaceAlpha', 1, 'LineWidth', 0.5);

    med = median(values);
    xline(ax, med, '--', 'Color', style.color.ink, 'LineWidth', style.line.reference);

    if panels(pp).log_scale
        set(ax, 'XScale', 'log');
    end
    set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink);
    xlim(ax, [edges(1) edges(end)]);
    if panels(pp).log_scale
        apply_nice_log_ticks(ax, 'x');
    end
    xlabel(ax, panels(pp).label, 'FontSize', style.font.label);
    if mod(pp - 1, n_cols) == 0
        ylabel(ax, 'Number of scenes', 'FontSize', style.font.label);
    end
    title(ax, sprintf('median %.3g   (n = %d)', med, numel(values)), ...
        'FontSize', style.font.note, 'FontWeight', 'normal', 'Color', style.color.inkSoft);

end

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
