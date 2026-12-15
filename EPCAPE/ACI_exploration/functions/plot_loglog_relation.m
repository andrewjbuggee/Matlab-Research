%% Figure: y against x on logarithmic axes, with binned medians and the least-squares power-law fit
%
% DESCRIPTION:
%   One panel per relationship. Each panel shows
%     * every sample as a small dot
%     * the median of y, and its middle 50 % (25th to 75th percentile), in
%       bins of x that hold equal numbers of samples. The binned medians
%       are a model-free view of the relationship: if they do not follow
%       the fitted line, the power law is the wrong description.
%     * the least-squares fit of ln(y) on ln(x), i.e. the power law
%       y = c x^slope. The slope is the "sensitivity" d ln y / d ln x: the
%       fractional change in y per fractional change in x.
%     * optionally a reference line with a given slope, drawn through the
%       middle of the data
%   and prints the slope with its confidence interval and the sample size.
%
%   The fits are NOT computed here. They are passed in, so that the
%   regression stays visible in the calling script.
%
% INPUTS:
%   panels   - struct array, one element per panel, with the fields
%                x, y             numeric vectors (physical units, > 0)
%                fit              fit of ln(y) on ln(x) from
%                                 fit_linear_model_block_bootstrap.m
%                x_label, y_label axis labels, with units
%                title            panel title
%                unit_name        what one sample is, for the note ('scenes', 'hours')
%                reference_slope  slope of the reference line (NaN = none)
%   opt      - struct with the fields
%                n_bins           number of equal-count bins of x
%                show_bins        true = draw the median and middle 50 % in the
%                                 equal-count bins (optional; default true)
%                reference_label  legend entry of the reference line
%                n_cols           number of panel columns
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: binned_statistics.m, apply_nice_log_ticks.m, EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_loglog_relation(panels, opt, style, png_path)

n_panels = numel(panels);

% the binned medians are drawn unless the caller turns them off (older callers do not set the field)
show_bins = ~isfield(opt, 'show_bins') || opt.show_bins;
n_cols = opt.n_cols;
n_rows = ceil(n_panels / n_cols);

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 4.6 * n_cols, 3.7 * n_rows + 0.5]);
layout = tiledlayout(fig, n_rows, n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');

legend_handles = gobjects(0);
legend_labels  = {};

for pp = 1:n_panels

    P = panels(pp);
    used = P.fit.used;                                  % the samples behind the fit
    x = P.x(:);
    y = P.y(:);

    ax = nexttile(layout);
    hold(ax, 'on');
    set(ax, 'XScale', 'log', 'YScale', 'log');

    if ~P.fit.ok
        text(ax, 0.5, 0.5, 'too few samples to fit', 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
            'FontSize', style.font.note, 'Color', style.color.inkSoft);
        title(ax, P.title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
        continue
    end


    % ----- every sample -----
    h_points = scatter(ax, x(used), y(used), style.marker.point, 'filled', ...
        'MarkerFaceColor', style.color.blue, 'MarkerFaceAlpha', 0.28, 'MarkerEdgeColor', 'none');


    % ----- medians in equal-count bins of x (only if opt.show_bins) -----
    h_bins = gobjects(0);
    if show_bins
        bin_edges = prctile(x(used), linspace(0, 100, opt.n_bins + 1));
        B = binned_statistics(x(used), y(used), bin_edges);

        h_bins = errorbar(ax, B.x_median, B.y_median, B.y_median - B.y_p25, B.y_p75 - B.y_median, 'o', ...
            'Color', style.color.ink, 'MarkerFaceColor', 'w', 'MarkerSize', style.marker.bin, ...
            'LineWidth', 1.1, 'CapSize', 0);
    end


    % ----- the fitted power law, over the central 96 % of x -----
    x_line = prctile(x(used), [2 98]);
    intercept = P.fit.beta(1);
    slope     = P.fit.beta(2);
    y_line = exp(intercept + slope * log(x_line));

    h_fit = plot(ax, x_line, y_line, '-', 'Color', style.color.orange, 'LineWidth', style.line.fit + 0.4);


    % ----- reference slope through the middle of the data -----
    h_ref = gobjects(0);
    if isfinite(P.reference_slope)
        x_mid = median(x(used));
        y_mid = exp(intercept + slope * log(x_mid));
        y_ref = y_mid * (x_line / x_mid) .^ P.reference_slope;
        h_ref = plot(ax, x_line, y_ref, '--', 'Color', style.color.reference, 'LineWidth', style.line.reference);
    end


    % ----- axes and the numbers -----
    set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'XGrid', 'on', 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'Layer', 'bottom');
    xlim(ax, prctile(x(used), [0.5 99.5]) .* [0.9 1.1]);
    ylim(ax, prctile(y(used), [0.5 99.5]) .* [0.8 1.6]);     % head room for the note
    apply_nice_log_ticks(ax, 'x');
    apply_nice_log_ticks(ax, 'y');
    xlabel(ax, P.x_label, 'FontSize', style.font.label);
    ylabel(ax, P.y_label, 'FontSize', style.font.label);
    title(ax, P.title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

    note = sprintf('slope = %+.2f  [%+.2f, %+.2f]\n%d %s on %d days', ...
        slope, P.fit.ci(2, 1), P.fit.ci(2, 2), P.fit.n, P.unit_name, P.fit.n_blocks);
    text(ax, 0.03, 0.97, note, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
        'FontSize', style.font.note, 'Color', style.color.ink, 'BackgroundColor', 'w', 'Margin', 2);

    % the legend is built once, from the first panel that has everything
    if isempty(legend_handles)
        legend_handles = [h_points, h_bins, h_fit];
        legend_labels  = {'one sample', 'median and middle 50 % in equal-count bins', ...
                          sprintf('least-squares fit of ln y on ln x (%g %% interval in brackets)', P.fit.confidence_pct)};
        if ~show_bins
            legend_labels(2) = [];                % no binned medians, so no legend entry for them
        end
        if ~isempty(h_ref)
            legend_handles(end + 1) = h_ref;
            legend_labels{end + 1}  = opt.reference_label;
        end
    end

end

if ~isempty(legend_handles)
    lgd = legend(legend_handles, legend_labels, 'Orientation', 'horizontal', 'NumColumns', 2, ...
        'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);
    lgd.Layout.Tile = 'south';
end

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
