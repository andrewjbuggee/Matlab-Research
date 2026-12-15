%% Figure: shortwave transmittance of cloud scenes grouped by aerosol or droplet number
%
% DESCRIPTION:
%   One row of two panels for each grouping variable (for example the CCN
%   concentration, the accumulation-mode aerosol number, the droplet number).
%   The scenes are split into equal-count groups (thirds) of that variable.
%
%   Left panel:  transmittance against liquid water path (LWP), one color
%                per group. The connected markers are the median
%                transmittance of each group in bins of LWP. Because LWP
%                controls most of the transmittance, the groups must be
%                compared AT THE SAME LWP: an aerosol effect shows up as the
%                curves of the groups lying above one another, in order.
%   Right panel: the mean transmittance of each group after every scene has
%                been moved to the same LWP and sun angle with the fitted
%                regression (adjust_for_covariates.m), with its confidence
%                interval (day-block bootstrap). This is the left panel
%                collapsed to one number per group.
%
% INPUTS:
%   W        - scene-window timetable (uses T_sw and lwp_gm2)
%   G        - struct array, one element per grouping variable:
%                group    group number of every scene (1 ... n_groups; NaN = none)
%                edges    group boundaries (quantile_groups.m)
%                stats    table from summarize_groups.m for the adjusted transmittance
%                name     name of the variable for the titles (e.g. 'CCN at 0.2 %')
%                units    its units for the legend (e.g. 'cm^{-3}')
%   S        - settings struct (uses lwpBinEdges_gm2, minBinCount, and the
%              reference conditions of the adjustment refLwp_gm2, refSza_deg)
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: binned_statistics.m, group_names.m, EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_transmittance_by_group(W, G, S, style, png_path)

n_vars = numel(G);

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 10.5, 3.5 * n_vars]);
layout = tiledlayout(fig, n_vars, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

% one y range for all right-hand panels, so that the rows can be compared:
% the widest span of the confidence intervals, with a margin
all_stats = vertcat(G.stats);
y_low  = min(all_stats.ci_low);
y_high = max(all_stats.ci_high);
margin = 0.15 * max(y_high - y_low, 0.02);
adjusted_limits = [y_low - margin, y_high + margin];

for vv = 1:n_vars

    n_groups = numel(G(vv).edges) - 1;
    [names, split_name, colors] = group_names(n_groups, style);


    % ---------------------------------------------------------------
    % ----- left: transmittance against LWP, colored by group -------
    % ---------------------------------------------------------------

    ax1 = nexttile(layout, [1 3]);
    hold(ax1, 'on');
    set(ax1, 'XScale', 'log');

    % the dots first, so that the median curves are drawn on top of them
    for gg = 1:n_groups
        in_group = G(vv).group == gg;
        scatter(ax1, W.lwp_gm2(in_group), W.T_sw(in_group), style.marker.point, 'filled', ...
            'MarkerFaceColor', colors(gg, :), 'MarkerFaceAlpha', 0.30, 'MarkerEdgeColor', 'none');
    end

    h_curves = gobjects(n_groups, 1);
    curve_labels = cell(n_groups, 1);
    for gg = 1:n_groups
        in_group = G(vv).group == gg;
        B = binned_statistics(W.lwp_gm2(in_group), W.T_sw(in_group), S.lwpBinEdges_gm2, S.minBinCount);
        shown = isfinite(B.y_median);
        if ~any(shown)
            shown(1) = true;                           % no bin has S.minBinCount scenes: a NaN point draws nothing, but
        end                                            % keeps the group in the legend (a small set of scenes)

        % a white line under the colored one separates the curve from the dots
        plot(ax1, B.x_median(shown), B.y_median(shown), '-', 'Color', 'w', 'LineWidth', style.line.fit + 2);
        h_curves(gg) = plot(ax1, B.x_median(shown), B.y_median(shown), '-o', 'Color', colors(gg, :), ...
            'LineWidth', style.line.fit, 'MarkerFaceColor', colors(gg, :), 'MarkerEdgeColor', 'w', ...
            'MarkerSize', style.marker.bin + 1);

        curve_labels{gg} = sprintf('%s %s: %.0f - %.0f %s', names(gg), split_name, ...
            G(vv).edges(gg), G(vv).edges(gg + 1), G(vv).units);
    end

    set(ax1, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'YGrid', 'on', 'XGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'XMinorGrid', 'off', 'Layer', 'bottom', ...
        'XTick', S.lwpBinEdges_gm2);
    xlim(ax1, [S.lwpBinEdges_gm2(1), S.lwpBinEdges_gm2(end)]);
    ylim(ax1, [0 1]);
    xlabel(ax1, 'Liquid water path (g m^{-2})', 'FontSize', style.font.label);
    ylabel(ax1, 'SW transmittance T_{SW}', 'FontSize', style.font.label);
    title(ax1, sprintf('Scenes grouped by %s', G(vv).name), 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
    legend(ax1, h_curves, curve_labels, 'Location', 'northeast', 'Box', 'off', ...
        'FontSize', style.font.note, 'TextColor', style.color.ink);


    % ---------------------------------------------------------------
    % ----- right: adjusted mean transmittance of each group --------
    % ---------------------------------------------------------------

    ax2 = nexttile(layout, [1 2]);
    hold(ax2, 'on');

    stats = G(vv).stats;
    for gg = 1:n_groups
        plot(ax2, [gg gg], [stats.ci_low(gg) stats.ci_high(gg)], '-', 'Color', colors(gg, :), 'LineWidth', 2.2);
        plot(ax2, gg, stats.mean(gg), 'o', 'MarkerFaceColor', colors(gg, :), 'MarkerEdgeColor', 'w', ...
            'MarkerSize', style.marker.bin + 4);
        text(ax2, gg + 0.10, stats.mean(gg), sprintf('%.3f\nn = %d\n%d days', stats.mean(gg), stats.n(gg), stats.n_days(gg)), ...
            'FontSize', style.font.note, 'Color', style.color.ink, 'VerticalAlignment', 'middle');
    end

    set(ax2, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'XTick', 1:n_groups, 'XTickLabel', names, ...
        'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'bottom');
    xlim(ax2, [0.5, n_groups + 0.9]);
    ylim(ax2, adjusted_limits);
    xlabel(ax2, sprintf('%s of %s', upper(extractBefore(split_name, 2)) + extractAfter(split_name, 1), G(vv).name), 'FontSize', style.font.label);
    ylabel(ax2, 'Adjusted T_{SW}', 'FontSize', style.font.label);
    title(ax2, sprintf('At LWP = %.0f g m^{-2}, SZA = %.0f%s', S.refLwp_gm2, S.refSza_deg, char(176)), ...
        'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

end

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
