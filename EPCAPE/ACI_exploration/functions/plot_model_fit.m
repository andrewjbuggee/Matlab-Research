%% Figure: the observed response against the response predicted by the fitted linear model
%
% DESCRIPTION:
%   One panel per fitted model. Every point is one sample: the prediction of
%   the WHOLE model (all predictors together) on the x axis, and the observed
%   response on the y axis. This is the plot the model's R^2 belongs to:
%       R^2 = 1 - sum( (observed - predicted)^2 ) / sum( (observed - mean)^2 )
%   Nothing is held fixed or removed here. plot_adjusted_response.m shows the
%   part of the same fit that belongs to one predictor.
%
%   THE LINE. The least-squares fit is the line observed = predicted. A straight
%   line fitted to these points has slope 1 and intercept 0 by construction,
%   because the residuals of a least-squares fit with an intercept average zero
%   and are uncorrelated with its predictions (standard property of ordinary
%   least squares). So the slope is no test of the model; the scatter is.
%
% INPUTS:
%   panels   - struct array, one element per panel, with the fields
%                predicted   prediction of the model, model units (n x 1; NaN
%                            for samples the fit did not use)
%                observed    observed response, model units (n x 1)
%                title       panel title
%                note        text printed under the title (char, may hold newlines)
%   opt      - struct with the fields
%                n_cols            number of panel columns
%                x_label, y_label  axis labels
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

function plot_model_fit(panels, opt, style, png_path)

n_panels = numel(panels);
n_rows   = ceil(n_panels / opt.n_cols);

% the same axis ranges in all panels, so that they can be compared; every sample is inside them
range_of = @(v) [min(v), max(v)] + 0.04 * (max(v) - min(v)) * [-1 1];    % min and max ignore NaN
x_limits = range_of(vertcat(panels.predicted));
y_limits = range_of(vertcat(panels.observed));

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 4.6 * opt.n_cols, 4.6 * n_rows + 0.4]);
layout = tiledlayout(fig, n_rows, opt.n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');

legend_handles = gobjects(0);

for pp = 1:n_panels

    P = panels(pp);
    ax = nexttile(layout);
    hold(ax, 'on');

    shown = isfinite(P.predicted) & isfinite(P.observed);

    h_points = scatter(ax, P.predicted(shown), P.observed(shown), style.marker.point, 'filled', ...
        'MarkerFaceColor', style.color.blue, 'MarkerFaceAlpha', 0.28, 'MarkerEdgeColor', 'none');
    h_fit = plot(ax, x_limits, x_limits, '-', 'Color', style.color.orange, 'LineWidth', style.line.fit + 0.4);

    set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'XGrid', 'on', 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'bottom');
    xlim(ax, x_limits);
    ylim(ax, y_limits);
    ax.XTick = -10:0.5:10;                                          % the same spacing on both axes
    ax.YTick = -10:0.5:10;

    xlabel(ax, opt.x_label, 'FontSize', style.font.label);
    ylabel(ax, opt.y_label, 'FontSize', style.font.label);
    title(ax, P.title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
    subtitle(ax, strsplit(P.note, newline), 'FontSize', style.font.note, 'Color', style.color.ink);   % outside the axes: hides no point

    if isempty(legend_handles) && any(shown)
        legend_handles = [h_points, h_fit];
    end

end

if ~isempty(legend_handles)
    lgd = legend(legend_handles, {'one cloud scene', 'least-squares fit (observed = predicted)'}, ...
        'Orientation', 'horizontal', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);
    lgd.Layout.Tile = 'south';
end

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
