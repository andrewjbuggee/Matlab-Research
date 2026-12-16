%% Figure: how much of the variance each predictor explains (alone, on average, and by itself)
%
% DESCRIPTION:
%   One panel per set of scenes and one row per group of predictors, with the
%   three measures of variance_shares.m:
%     open circle    R2 of a fit with this group only ("alone")
%     filled circle  its average contribution over all orders of entry; the
%                    filled circles of one panel add up to R2 of the full model
%     bar            what is lost when it is removed ("unique")
%   A long distance between the open circle and the bar means that the group
%   shares most of what it explains with the other predictors.
%
% INPUTS:
%   sets     - struct array, one element per panel, with the fields
%                T        table from variance_shares.m (the same groups in every panel)
%                title    panel title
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

function plot_variance_shares(sets, style, png_path)

n_panels = numel(sets);
n_groups = height(sets(1).T);

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 4.1 * n_panels + 1.0, 0.36 * n_groups + 1.7]);
layout = tiledlayout(fig, 1, n_panels, 'TileSpacing', 'loose', 'Padding', 'compact');

for pp = 1:n_panels

    T = sets(pp).T;
    ax = nexttile(layout);
    hold(ax, 'on');

    for gg = 1:n_groups
        plot(ax, [T.unique(gg) T.alone(gg)], [gg gg], '-', 'Color', [0.78 0.78 0.77], 'LineWidth', 1.6, 'HandleVisibility', 'off');
        text(ax, 1.02, gg, sprintf('%.3f', T.average(gg)), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
            'FontSize', style.font.note, 'Color', style.color.ink, 'Clipping', 'off');
    end
    text(ax, 1.02, 0.45, 'average', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
        'FontSize', style.font.note, 'Color', style.color.inkSoft, 'Clipping', 'off');

    h_unique  = plot(ax, T.unique, 1:n_groups, '|', 'Color', style.color.ink, 'MarkerSize', 9, 'LineWidth', 1.8);
    h_alone   = plot(ax, T.alone, 1:n_groups, 'o', 'MarkerEdgeColor', style.color.blue, 'MarkerFaceColor', 'w', ...
        'MarkerSize', style.marker.bin + 1, 'LineWidth', 1.4);
    h_average = plot(ax, T.average, 1:n_groups, 'o', 'MarkerEdgeColor', style.color.blue, 'MarkerFaceColor', style.color.blue, ...
        'MarkerSize', style.marker.bin + 1, 'LineWidth', 1.4);

    set(ax, 'YDir', 'reverse', 'YTick', 1:n_groups, 'YTickLabel', [], 'FontSize', style.font.tick, 'TickDir', 'out', ...
        'Box', 'off', 'Layer', 'bottom', 'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'XGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1);
    if pp == 1, set(ax, 'YTickLabel', T.group); end
    xlim(ax, [0 1]);
    ylim(ax, [0.1, n_groups + 0.6]);
    xlabel(ax, 'Share of the variance of LW down', 'FontSize', style.font.label);
    title(ax, sets(pp).title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

end

lgd = legend([h_unique, h_average, h_alone], {'unique: lost when it is removed', 'average over all orders of entry (adds up to R^2)', ...
    'alone: R^2 without the others'}, 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);
lgd.Layout.Tile = 'south';

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
