%% Figure: estimates with confidence intervals against the liquid water path, one or more panels
%
% DESCRIPTION:
%   Each panel shows one kind of estimate (a difference between two groups of
%   scenes, or a fitted slope) for a row of liquid water path bins, as markers
%   with vertical bars for the confidence intervals, for one or more series.
%   A panel can also carry curves, for example the value that a radiative
%   transfer calculation predicts. The liquid water path axis is logarithmic
%   and the same in every panel, so that panels with different quantities can
%   be compared bin by bin without a second y axis.
%
%   Series of one panel are moved apart by a few percent in x, so that their
%   bars do not cover each other.
%
% INPUTS:
%   panels   - struct array, one element per panel, with the fields
%                series    struct array with the fields
%                            lwp_gm2, estimate, ci_low, ci_high   vectors, one value per bin
%                            label, color (1 x 3), marker ('o', 's', '^')
%                curves    struct array with the fields lwp_gm2, value, label,
%                          color, line_style ([] = no curves)
%                y_label, title
%                y_limits  [low high]
%                legend_location   e.g. 'northeast'
%   opt      - struct with the fields
%                x_limits  [low high] of the liquid water path axis (g m-2)
%                n_cols    number of panel columns
%                shade     [low high] of a shaded range of the liquid water path
%                          (g m-2), [] = none
%                shade_label  text at the top of the shaded range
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

function plot_estimates_by_lwp(panels, opt, style, png_path)

n_panels = numel(panels);
n_rows = ceil(n_panels / opt.n_cols);

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 5.8 * opt.n_cols, 4.5 * n_rows]);
layout = tiledlayout(fig, n_rows, opt.n_cols, 'TileSpacing', 'loose', 'Padding', 'compact');

for pp = 1:n_panels

    P = panels(pp);
    ax = nexttile(layout);
    hold(ax, 'on');
    set(ax, 'XScale', 'log');
    xlim(ax, opt.x_limits);
    ylim(ax, P.y_limits);

    % ----- shaded range and zero line, behind everything -----
    if ~isempty(opt.shade)
        patch(ax, opt.shade([1 2 2 1]), P.y_limits([1 1 2 2]), style.color.band, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        text(ax, sqrt(prod(opt.shade)), P.y_limits(1) + 0.03 * diff(P.y_limits), opt.shade_label, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'FontSize', style.font.note, 'Color', style.color.inkSoft);
    end
    plot(ax, opt.x_limits, [0 0], '-', 'Color', style.color.reference, 'LineWidth', style.line.reference, 'HandleVisibility', 'off');

    handles = gobjects(0);
    labels  = {};

    % ----- curves -----
    for cc = 1:numel(P.curves)
        C = P.curves(cc);
        handles(end + 1) = plot(ax, C.lwp_gm2, C.value, C.line_style, 'Color', C.color, 'LineWidth', 1.8);   %#ok<AGROW>
        labels{end + 1}  = char(C.label);                                                                    %#ok<AGROW>
    end

    % ----- estimates with their intervals -----
    n_series = numel(P.series);
    for ss = 1:n_series
        Q = P.series(ss);
        shift = 1.035 ^ (2 * (ss - (n_series + 1) / 2));             % a few percent to the left or right
        x = Q.lwp_gm2(:) * shift;
        excludes_zero = Q.ci_low(:) > 0 | Q.ci_high(:) < 0;

        errorbar(ax, x, Q.estimate(:), Q.estimate(:) - Q.ci_low(:), Q.ci_high(:) - Q.estimate(:), 'LineStyle', 'none', ...
            'Color', Q.color, 'LineWidth', 1.6, 'CapSize', 0, 'HandleVisibility', 'off');
        % open markers: the interval includes zero; filled markers: it does not
        plot(ax, x, Q.estimate(:), Q.marker, 'MarkerSize', style.marker.bin + 1, 'MarkerEdgeColor', Q.color, ...
            'MarkerFaceColor', 'w', 'LineWidth', 1.4, 'HandleVisibility', 'off');
        plot(ax, x(excludes_zero), Q.estimate(excludes_zero), Q.marker, 'MarkerSize', style.marker.bin + 1, ...
            'MarkerEdgeColor', Q.color, 'MarkerFaceColor', Q.color, 'LineWidth', 1.4, 'HandleVisibility', 'off');

        handles(end + 1) = plot(ax, NaN, NaN, [Q.marker '-'], 'Color', Q.color, 'MarkerFaceColor', Q.color, ...
            'MarkerSize', style.marker.bin + 1, 'LineWidth', 1.6);                                           %#ok<AGROW>
        labels{end + 1}  = char(Q.label);                                                                    %#ok<AGROW>
    end

    % ----- axes -----
    apply_nice_log_ticks(ax, 'x');
    set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', 'Layer', 'bottom', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1);
    xlabel(ax, 'Liquid water path (g m^{-2})', 'FontSize', style.font.label);
    ylabel(ax, P.y_label, 'FontSize', style.font.label);
    title(ax, P.title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
    legend(ax, handles, labels, 'Location', P.legend_location, 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);

end

% what the fill of a marker means, under the panels
xlabel(layout, 'filled marker: interval excludes zero        open marker: interval includes zero', ...
    'FontSize', style.font.note, 'Color', style.color.inkSoft);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
